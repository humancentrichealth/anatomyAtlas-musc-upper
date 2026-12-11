# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay native cap and physical contours for all six registered specimens."""
import json
import os
from pathlib import Path
import sys

import author as m
import native_cap_audit as audit

LOCAL_RUN=m.HERE/os.getenv("W77_P3_REGIONAL_NATIVE",m.RUN.name)


def evidence(scope):
    directory=LOCAL_RUN/f"field-{scope}"/"export"
    leaf=directory/(m.stem(scope)+".10d")
    return leaf,leaf.with_suffix(".sdfb"),directory/"sections"/(scope+".json")


def area(poly):
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))*.5e-10


def inside(point,poly):
    x,y=point
    return bool(sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]
                    for a,b in zip(poly,poly[1:]+poly[:1]))%2)


def centre(poly):
    return tuple(sum(point[k] for point in poly)/len(poly) for k in range(2))


def make(side,kind,primary,evidence_folder=None):
    section=f"{side}-{kind}"
    leaf,field,descriptor=evidence(section+"-interface")
    tissue,tissue_field,tissue_descriptor=evidence(section+"-contents")
    a=json.loads(descriptor.read_bytes())
    b=json.loads(tissue_descriptor.read_bytes())
    plane=a["plane_abcd"]
    assert plane==b["plane_abcd"]
    assert a["source_sha256"]==m.A.sha(leaf) and b["source_sha256"]==m.A.sha(tissue)
    wall=audit.mesh_planes(leaf,plane)
    assert len(wall)==2
    outer,inner=sorted(wall,key=area,reverse=True)
    sources=audit.mesh_planes(primary,plane)
    target=min(sources,key=lambda p:abs(area(inner)-area(p))+sum((x-y)**2 for x,y in zip(centre(p),centre(inner)))*1.e-10)
    tendon=audit.mesh_planes(tissue,plane)
    expected={"bicipital":1,"carpal":8,"digital":2}[kind]
    physical_area=area(inner)
    contained_area=sum(area(p) for p in tendon if all(inside(v,inner) for v in p))
    result=audit.exact_centroid_filter(field,leaf,plane)
    assert result["rawRendererTriangles"]==a["lumen_triangles"]
    centroids,_=audit.section_caps(field,plane)
    projected=[(p[0]*1e8,p[2]*1e8) for p in centroids]
    exposed_occupied=sum(inside(p,inner) and any(inside(p,k) for k in tendon) for p in projected)
    cy=-plane[3]
    cx,cz=(a*1e-8 for a in centre(inner))
    wall_x=(max(x for x,_ in outer)+max(x for x,_ in inner))*.5e-8
    wall_z=(min(z for _,z in outer)+max(z for _,z in outer))*.5e-8
    # Positive path runs longitudinally through a teaching crop with open ends.
    route=audit.inspect_routes(field,{"opened-teaching-interface":(cx,cy,cz)},
        {"opened-teaching-interface":lambda xyz:abs(xyz[0]-cx)<.001 and abs(xyz[2]-cz)<.001})
    _,sample,nearest,world,_,_=audit.renderer_field(field)
    route_nodes=route["anchors"]["opened-teaching-interface"]["exteriorPathM"]
    route["minimumPositivePathSdfM"]=min(sample(nearest(q)) for q in route_nodes)
    assert route["lattice"]["dim"]==(48,48,48) and route["minimumPositivePathSdfM"]>0
    wall_node=nearest((wall_x,cy,wall_z))
    assert sample(wall_node)<0
    tendon_points=[(p[0]*1.e-8,cy,p[1]*1.e-8) for p in map(centre,tendon)]
    _,tissue_sample,tissue_nearest,tissue_world,_,_=audit.renderer_field(tissue_field)
    nodes=[tissue_nearest(point) for point in tendon_points]
    result.update({**m.A.RIGHTS_JSON,"sourceSha256":m.A.sha(leaf),"fieldSha256":m.A.sha(field),
      "intactPrimarySha256":m.A.sha(primary),"intactTissueSourceSha256":m.A.sha(tissue),"planeAbcd":plane,
      "intactTendonContourCount":len(tendon),"expectedIntactTendonContourCount":expected,
      "qualifiedOccupiedInterfaceTriangles":exposed_occupied,
      "remainingInteriorRendererTriangles":result["centroidsInsideNativeContour"]-exposed_occupied,
      "openDissectionSignedPath":route,
      "nativeWallSignedSample":{"xyzM":world(wall_node),"signedDistanceM":sample(wall_node)},
      "physicalIntactTendonCentroidM":tendon_points,
      "intactTendonSignedSamples":[{"xyzM":tissue_world(node),"signedDistanceM":tissue_sample(node)} for node in nodes],
      "intactWallInterfaceAreaMm2":area(target),"radialWallContourAreaMm2":area(outer)-physical_area,
      "matchedPrimaryLoopCentreDifferenceMm":sum((x-y)**2 for x,y in zip(centre(target),centre(inner)))**.5*1.e-5,
      "registeredTendonCrossSectionMm2":sum(map(area,tendon)),"tendonCrossSectionInsideInnerWallMm2":contained_area,
      "remainingGeometricFluidAdjacentAreaMm2":physical_area-contained_area,
      "tissueDescriptorTriangles":b["cut_wall_triangles"],"wallDescriptorTriangles":a["cut_wall_triangles"],
      "intactTendonMeshContoursShaSource":"Native axis-plane measurements in the same body coordinates"})
    if kind=="carpal":
        def station(series):
            x,y,z,*_=m.linear(series,cy*1000)
            return m.welt(side,(x,y,z))

        def layers(station_millimetres):
            x,_,z=station_millimetres
            point=(x*1.e5,z*1.e5)
            assert not inside(point,inner)
            return sorted(area(poly) for poly in sources if inside(point,poly))

        fpl=layers(station(m.flexor("fpl",0)))
        median=layers(station(m.median()))
        roof=layers(m.welt(side,(1.08,cy*1000,23.6)))
        assert len(fpl)==3 and len(median)==1 and len(roof)==1
        result["roofedCarpalTunnelNativeRelations"]={"FPLTendonRadialLumenAndRadialWallMm2":fpl,
            "medianNerveMm2":median[0],"flexorRetinaculumMm2":roof[0],
            "allThreeStationCentresOutsideSelectedCommonFlexorLumen":True}
    populated,populated_field,populated_descriptor=evidence(section+"-populated")
    if populated.exists():
        sample_descriptor=json.loads(populated_descriptor.read_bytes())
        assert sample_descriptor["source_sha256"]==m.A.sha(populated)
        assert sample_descriptor["plane_abcd"]==plane
        populated_loops=audit.mesh_planes(populated,plane)
        assert len(populated_loops)==len(tendon)+2
        populated_caps,populated_components=audit.section_caps(populated_field,plane)
        residual=sum(inside((p[0]*1.e8,p[2]*1.e8),inner) and not any(inside((p[0]*1.e8,p[2]*1.e8),k) for k in tendon)
                     for p in populated_caps)
        _,phi,find,locate,_,_=audit.renderer_field(populated_field)
        nodes=[find(x) for x in tendon_points]
        retained=[{"xyzM":locate(node),"signedDistanceM":phi(node)} for node in nodes]
        assert all(x["signedDistanceM"]<0 for x in retained) and residual>0
        result["populatedSectionSignedResidualClearance"]={"source":m.A.pin(populated),"field":m.A.pin(populated_field),
            "descriptor":m.A.pin(populated_descriptor),"exactPhysicalContours":len(populated_loops),
            "rawPositiveTriangles":len(populated_caps),"trueResidualClearanceTriangles":residual,
            "nativeRetainedTendonSamples":retained,"sampledComponents":len(populated_components)}
    if evidence_folder is not None:
        m.A.write_json(evidence_folder/(section+".json"),result)
    print(section, {k:result[k] for k in ("centroidsInsideNativeContour","tissueDescriptorTriangles","intactTendonContourCount","matchedPrimaryLoopCentreDifferenceMm","registeredTendonCrossSectionMm2","tendonCrossSectionInsideInnerWallMm2")},flush=True)
    return result


if __name__=="__main__":
    primary=Path(sys.argv[1]) if len(sys.argv)>1 else m.RUN/"geometry/export/whole.10d"
    for side in m.SIDES:
        for kind in m.KINDS:
            try:
                make(side,kind,primary,m.RUN/"measurements")
            except (AssertionError,ValueError,FileNotFoundError) as error:
                print(side,kind,type(error).__name__,str(error),flush=True)
