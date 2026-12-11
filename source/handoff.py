# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze only a physically and natively qualified upper-limb candidate."""
import json
from math import dist
import os
from pathlib import Path
from struct import unpack_from

import complete as p

m=p.m
A=p.A
C=p.C
AUDIT=p.g.audit


def pin(path):
    result=A.pin(path)
    if os.name=="nt" and len(result["path"])>=248 and not result["path"].startswith("\\\\?\\"):
        result["path"]="\\\\?\\"+os.path.normpath(result["path"])
    return result


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def descriptor(name):
    return "outputs/sections/"+name+".json"


def semantic_id(iri):
    value=0xcbf29ce484222325
    for byte in iri.encode("utf-8"):
        value=((value^byte)*0x100000001b3)&0xffffffffffffffff
    return value&0xfffffffffffffff


def radial_metrology(wall_path,tendon_path,plane):
    inner=min(AUDIT.mesh_planes(wall_path,plane),key=p.g.area)
    convex_forms=[]
    cx,cz=p.g.centre(inner)
    for a,b in zip(inner,inner[1:]+inner[:1]):
        nx,nz=b[1]-a[1],a[0]-b[0]
        scale=nx*(a[0]-cx)+nz*(a[1]-cz)
        convex_forms.append((nx/scale,nz/scale))

    def gauge(point):
        x,z=point[0]-cx,point[1]-cz
        return max(a*x+b*z for a,b in convex_forms)

    def edge_minimum(a,b):
        def evaluate(t):
            return gauge((a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t))
        lo,hi=0.,1.
        for _ in range(24):
            v=lo+(hi-lo)/3
            w=hi-(hi-lo)/3
            if evaluate(v)<=evaluate(w):
                hi=w
            else:
                lo=v
        return evaluate((lo+hi)/2)

    measured=[]
    for tendon in AUDIT.mesh_planes(tendon_path,plane):
        low=0. if p.g.inside((cx,cz),tendon) else min(edge_minimum(a,b) for a,b in zip(tendon,tendon[1:]+tendon[:1]))
        high=max(map(gauge,tendon))
        assert 0<=low<high<1,(low,high)
        measured.append([low,high])
    return {"radialDepth":[min(k[0] for k in measured),max(k[1] for k in measured)],"perTendonBounds":measured,
            "sectionAxisM":[cx*1.e-8,-plane[3],cz*1.e-8],
            "normalization":"Intrinsic sleeve axis at 0 and exact native inner wall at 1 along each in-plane ray. Bounds from retained native tendon contours."}


def observed(kind,side):
    label=f"{side}-{kind}"
    result=p.g.make(side,kind,p.LEAF)
    i=m.KINDS.index(kind)
    assert result["wallDescriptorTriangles"]>=200 and result["tissueDescriptorTriangles"]>=200,result
    assert result["qualifiedOccupiedInterfaceTriangles"]>=350 and result["offTargetComponents"]==0,result
    assert result["intactTendonContourCount"]==result["expectedIntactTendonContourCount"],result
    assert result["registeredTendonCrossSectionMm2"]==result["tendonCrossSectionInsideInnerWallMm2"],result
    assert result["matchedPrimaryLoopCentreDifferenceMm"]<.055,result
    assert abs(result["intactWallInterfaceAreaMm2"]-result["physicalContourAreaMm2"])<.2,result
    assert result["populatedSectionSignedResidualClearance"]["trueResidualClearanceTriangles"]>0
    depth=radial_metrology(p.g.evidence(label+"-interface")[0],p.g.evidence(label+"-contents")[0],result["planeAbcd"])
    receipt=C/"review"/(label+"-registered-occupied-interface-measured.json")
    proof="One registered sleeve inner contour matches the intact primary contour. Qualified exposure requires native cap triangle centroids inside both that physical contour and a physically contained retained tendon section. Residual clearance and signed raster boundary samples are excluded."
    A.write_json(receipt,{**result,"target":m.CAVITIES[i],"compartmentOccupancy":"tissue-occupied-dissection-interface",
      "proof":proof,"side":side,"radialDepth":depth["radialDepth"],"radialMetrology":depth})
    source=[*p.g.evidence(label+"-interface"),*p.g.evidence(label+"-contents"),*p.g.evidence(label+"-populated"),receipt]
    return {"mode":"occupied-interface","member":descriptor(label+"-interface"),"sourceSha256":result["sourceSha256"],
      "intactPrimarySha256":result["intactPrimarySha256"],"intactTissueSection":descriptor(label+"-contents"),
      "intactTissueIri":m.CONTENTS[i],"intactTissueSourceSha256":result["intactTissueSourceSha256"],
      "intactRegistrationEvidence":pin(receipt),"qualifiedIntactTissueTriangles":result["tissueDescriptorTriangles"],
      "genuineLumenTriangles":result["qualifiedOccupiedInterfaceTriangles"],
      "excludedBoundaryTriangles":result["rawRendererTriangles"]-result["qualifiedOccupiedInterfaceTriangles"],
      "excludedRasterBoundaryTriangles":result["excludedBoundaryTriangles"],
      "excludedResidualClearanceTriangles":result["remainingInteriorRendererTriangles"],"offTargetComponents":0,
      "boundaryComparison":pin(receipt),"radialDepth":depth["radialDepth"],"sameCoordinateInterfaceProof":proof,
      "cutawayReceipt":pin(receipt),"artifacts":[pin(path) for path in source]}


def geometry():
    vertices,_,_,digest=AUDIT.geometry(p.LEAF)
    raw_proof=m.RUN/"whole-geometric-screen.json"
    mesh=read(raw_proof) if raw_proof.exists() else {}
    if mesh.get("meshSHA256")!=digest:
        mesh=AUDIT.screen(p.LEAF)
    assert mesh["triangles"]>=6000 and mesh["properCrossings"]==mesh["unbalancedEdges"]==0 and set(map(int,mesh["edgeMultiplicity"]))=={2},mesh
    skeletal=A.section_bytes(p.LEAF,16)
    lexical=A.section_bytes(p.LEAF,8)
    joints,anchors_count=unpack_from("<HH",skeletal,8)
    assert skeletal[:4]==b"SKL2" and joints==len(m.rig_spec()) and anchors_count==len(list(m.landmarks()))
    native_joints=[]
    for i,(name,parent) in enumerate(m.rig_spec()):
        iri=name if name.startswith("urn:") else m.ASSET+"#"+name
        uid,registered_parent=unpack_from("<QH",skeletal,32+64*i)
        assert registered_parent==(65535 if parent is None else parent)
        assert uid==semantic_id(iri) and iri.encode("utf-8") in lexical
        native_joints.append({"joint":i,"iri":iri,"nativeParent":registered_parent})
    anchors=[]
    for i,(label,joint,xyz) in enumerate(m.landmarks()):
        at=32+64*(joints+i)
        iri=m.ASSET+"#"+label
        uid,parent,child=unpack_from("<QHH",skeletal,at)
        a,b=unpack_from("<3f",skeletal,at+16),unpack_from("<3f",skeletal,at+28)
        point=[v*.001 for v in xyz]
        # The native anchors store three float32 coordinates in metres.
        assert uid==semantic_id(iri) and parent==0 and child==joint and a==b and dist(a,point)<2.e-8
        assert iri.encode("utf-8") in lexical
        proximity=min(dist(a,v) for v in vertices)
        assert proximity<=.0001,(label,proximity)
        anchors.append({"iri":iri,"joint":joint,"xyzM":a,"sourceCoordinateEncodingErrorM":dist(a,point),
                        "nearestNativeVertexM":proximity})
    dynamics=[]
    for side in m.SIDES:
        for kind in ("proximal","common-flexor","index-A2"):
            source=p.X/"actuator-witness"
            paths=[source/f"{side}-{kind}-{phase}.10d" for phase in ("rest","glide","recovered")]
            mesh_views=[AUDIT.geometry(path) for path in paths]
            assert mesh_views[0][3]==mesh_views[2][3]
            ys=[sum(v[1] for v in vertices)/len(vertices) for vertices,_,_,_ in mesh_views]
            assert .0008<ys[1]-ys[0]<.0013 and ys[0]==ys[2],(side,kind,ys)
            dynamics.append({"side":side,"landmark":kind,"sources":[pin(path) for path in paths],
                             "centroidAxialM":ys,"glideDisplacementMm":(ys[1]-ys[0])*1000})
    ordered_pulleys=[]
    for side in m.SIDES:
        for i,(digit,_,_,_) in enumerate(m.DIGITS):
            previous=None
            for j in range(5):
                profile=m.pulley(i,j)
                if previous is not None:
                    assert previous>profile[0][1]
                previous=profile[-1][1]
                witness=tuple(x*.001 for x in m.oval(side,profile[2],24)[0])
                nearest=min(vertices,key=lambda xyz:dist(witness,xyz))
                assert dist(witness,nearest)<.0001
                ordered_pulleys.append({"side":side,"digit":digit,"pulley":f"A{j+1}",
                    "shaftOrVolarJointLevel":"shaft" if j%2 else "joint and volar plate level",
                    "authoredCuffSpanYmm":[profile[-1][1],profile[0][1]],"nativeInnerWallPointM":nearest,
                    "nativeInnerWallPointRegistrationErrorM":dist(witness,nearest)})
    guide=C/"geometry-qualification.json"
    A.write_json(guide,{**A.RIGHTS_JSON,"source":pin(p.LEAF),"mesh":mesh,"nativeSkl2Joints":native_joints,"registeredAnchorVertexDrift":anchors,
                       "nativeTendonGlide":dynamics,"nativeOrderedDigitalPulleys":ordered_pulleys,
                       "anatomicalChartEmbedding":{"left":"X=128+0.074*(255-y)+x; Y=y; Z=z",
                           "right":"X=-(128+0.074*(255-y)+0.966*x); Y=y; Z=1.1+0.966*z","inputUnits":"mm"}})
    return mesh, guide


def freeze():
    mesh,guide=geometry()
    assert A.sha(p.PRIMARY)==A.sha(p.STRICT)
    model=read(C/"model-validation.json")["response"]["result"]
    if "structuredContent" in model:
        model=model["structuredContent"]
    else:
        model=json.loads(model["content"][0]["text"])
    assert model["status"]=="pass" and read(C/"verify-native.json")["overall_technical_status"]=="pass"
    targets={}
    for iri,kind in zip(m.CAVITIES,m.KINDS):
        targets[iri]={**observed(kind,"left"),"counterparts":[observed(kind,"right")]}
    planes={name:{"member":descriptor(name),"reason":reason} for (name,_),reason in zip(m.CONTROL_PLANES,(
        "Whole native coronal shoulder-to-hand morphology with neutral interior assignment.",
        "Whole native axial view at the registered distal palm station and intrinsic muscle planes.",
        "Whole native axial mid-forearm flexor and extensor compartments.",))}
    field_info,*_=AUDIT.renderer_field(p.FIELD)
    assert field_info["dim"]==(56,56,56),field_info
    native_sections={}
    for name,plane in (*m.CONTROL_PLANES,*((x,m.plane(x.split("-")[1])) for x in (*m.REGIONS,*m.POPULATED))):
        path=p.X/"sections"/(name+".json")
        raw=read(path)
        assert len(raw["plane_abcd"])==4 and all(abs(a-b)<1.e-8 for a,b in zip(raw["plane_abcd"],plane))
        assert raw["cut_wall_triangles"]>=200,(name,raw)
        source=p.LEAF if name in planes else p.X/(m.stem(name)+".10d")
        assert raw["source_sha256"]==A.sha(source)
        native_sections[name]={"member":descriptor(name),"sourceMember":"outputs/"+source.name,
            "sourceSha256":raw["source_sha256"],"plane":raw["plane_abcd"],"wallTriangles":raw["cut_wall_triangles"],
            "lumenTriangles":raw["lumen_triangles"],"pickGroups":raw["pick_groups"]}
    review=C/"target-and-plane-qualification.json"
    A.write_json(review,{**A.RIGHTS_JSON,"targetReviews":targets,"planeReviews":planes,"nativeSections":native_sections,
                        "wholeField":field_info})
    files={"leaf":pin(p.LEAF),"field":pin(p.FIELD),"bundle":pin(p.PRIMARY),
           "structureVault":pin(C/(m.SLUG+".q42")),"elementVault":pin(C/"element.q42")}
    views={key:pin(p.PREVIEW/(name+"-view-assumed.png")) for key,name in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    receipts=[pin(q) for q in (guide,review,C/"model-validation.json",C/"parameter-ledger.json",C/"semantic-parity.json",
        C/"source-register.json",C/"hmc-member-evidence.json",C/"verify-native.json",p.PREVIEW/"review-receipt.json")]
    receipts.extend(pin(q) for q in sorted((C/"review").glob("*-measured.json")))
    independent=m.HERE/"supervisor/paired-upper-occupied-cap-replay-h.json"
    if independent.exists():
        receipts.append(pin(independent))
    row={"job":m.JOB,"assetId":m.ASSET,"producer":m.PRODUCER,"scope":p.s.SCOPE,"openScope":p.s.OPEN,"mode":"repaired",
         "packageRoot":str(m.HERE),"files":files,"threeViews":views,"strictHmc":pin(p.STRICT),"reviewEvidence":receipts}
    selection=m.HERE/"selection.json"
    A.write_json(selection,{**A.RIGHTS_JSON,"licenseUrl":A.LICENSE_IRI,"schema":"qualia.anatomy.wave77.selection/v1","rows":[row]})
    claims={e["path"]:e for e in (*files.values(),*views.values(),*receipts,row["strictHmc"],pin(selection))}
    for obs in targets.values():
        for item in [obs,*obs["counterparts"]]:
            for fact in item["artifacts"]:
                claims[fact["path"]]=fact
    for path in [Path(__file__),C/"source.vibe",C/"repack.vibe",m.RUN/"whole-geometric-screen.json",
                 m.RUN/"geometry/export/whole.10d",*p.X.rglob("*"),*(C/"supplementary").rglob("*")]:
        if path.is_file():
            entry=pin(path)
            claims[entry["path"]]=entry
    handoff={**A.RIGHTS_JSON,"licenseUrl":A.LICENSE_IRI,"schema":"qualia.anatomy.producer-handoff/v1","job":m.JOB,
         "assetId":m.ASSET,"producer":m.PRODUCER,"candidateRun":"canonical","geometryAttempt":m.RUN.name,
         "hmc":str(p.PRIMARY),"candidateMember":"outputs/"+p.LEAF.name,"fieldMember":"outputs/"+p.FIELD.name,
         "meshTriangleCount":mesh["triangles"],"reopenMatch":True,"scope":p.s.SCOPE,"openScope":p.s.OPEN,
         "targetReviews":targets,"planeReviews":planes,"sections":native_sections,"artifacts":list(claims.values())}
    print(A.write_json(m.HERE/"producer-handoff.json",handoff),flush=True)


if __name__=="__main__":
    freeze()
