# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compile the bilateral partonomy and registered dissection semantics."""
import json

import author as m

A=m.A
C=m.CANON
NS=A.NS
PREFIX=f"""@prefix a: <{NS}> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
"""
LITERATURE=(
    ("https://pmc.ncbi.nlm.nih.gov/articles/PMC11571722/","Human lumbrical dissection and variation"),
    ("https://pmc.ncbi.nlm.nih.gov/articles/PMC10508329/","Human intrinsic hand anatomy with sonographic comparison"),
    ("https://pubmed.ncbi.nlm.nih.gov/11534415/","Human long-head biceps labral origin"),
    ("https://pubmed.ncbi.nlm.nih.gov/8376203/","Human intertubercular groove histology"),
)
SCOPE="Bilateral adult reference pectoral girdle, shoulder, arm, forearm, wrist and intrinsic hand, with independent left and right registered topology. The common bursa covers four deep and four superficial flexor tendon courses. The FPL radial sheath and median nerve are separately modeled."
OPEN="Illustrative body dimensions, tendon and pulley thickness and movement envelope. The dissection highlights tissue occupancy in the actual registered cut. The clearance around the tendon is geometric and fluid volume and clinical calibration remain open."
OSSEOUS_CONCAVITY="urn:qualia:anatomy:medical-atlas:limb:adult-reference:female-bilateral-twenty-seven-bone-articulated-hand-skeletons-eight-carpals-five-metacarpals-fourteen-phalanges-and-sesamoids-skl2:r3#bilateral-carpal-tunnel-osseous-concavity-lumen"
FMA="http://purl.org/sig/ont/fma/fma"
UBO="http://purl.obolibrary.org/obo/UBERON_"
FV="C:/github/ontology/biomedical/FMA/fma.q42"
UV="C:/github/ontology/biomedical/uberon/uberon.q42"
TERMS=((FMA+"9621","muscle of upper limb",FV),(FMA+"37670","biceps brachii",FV),(FMA+"42352","carpal tunnel",FV),
       (UBO+"0002102","forelimb",UV),(UBO+"0001507","biceps brachii",UV),(UBO+"0035038","carpal tunnel",UV))


def graph():
    root=m.ASSET
    def iri(name):
        return f"<{root}#{name}>"

    rights=f'<{root}> dct:rights "{A.RIGHTS}" ; dct:license <{A.LICENSE_IRI}> .\n'
    facts=[f'<{root}> a a:HumanAnatomy ; rdfs:label "Bilateral shoulder, forearm and intrinsic hand muscles" .',
           f'<{m.TISSUE}> a a:MusculotendinousTissue ; a:partOf <{root}> .',f'<{m.NEUTRAL}> a a:UnassignedExactControlPick .']
    facts.extend((f'<{root}> a:uberonReference <{UBO}0002102> .',f'<{m.TISSUE}> a:fmaReference <{FMA}9621> .'))
    for kind,target,contents in zip(m.KINDS,m.CAVITIES,m.CONTENTS):
        facts.extend((f'<{target}> a a:AnatomicalCavity ; a:partOf <{m.TISSUE}> ; a:compartmentIdentity "{kind}" ; a:compartmentOccupancy "tissue-occupied-dissection-interface" ; a:registeredTissue <{contents}> .',
                      f'<{contents}> a a:RetainedTendonTissue ; a:partOf <{m.TISSUE}> .'))
    parts=m.MeshDraft()
    for side in m.SIDES:
        shoulder=m.add_proximal(parts,side)
        forearm=m.add_forearm(parts,side)
        hand=m.add_hand(parts,side)
        for region,items in zip(("shoulder-arm","forearm-wrist","intrinsic-hand"),(shoulder,forearm,hand)):
            parent=iri(f"{side}-{region}")
            facts.append(f'{parent} a a:NamedRegion ; a:side "{side}" ; a:partOf <{m.TISSUE}> .')
            for part in items:
                name=part.replace("_","-")
                facts.append(f'{iri(name)} a a:NativeAnatomicalPart ; a:partOf {parent} ; rdfs:label "{name.replace("-"," ")}" .')
        bursa=iri(side+"-carpal-common-flexor-ulnar-bursa")
        polar=iri(side+"-fpl-radial-bursa")
        tunnel=iri(side+"-roofed-carpal-tunnel")
        roof=iri(side+"-flexor-retinaculum")
        sulcus=iri(side+"-sulcus-carpi-osseous-reference")
        facts.extend((f'{tunnel} a a:AnatomicalCanal ; a:roofedBy {roof} ; a:osseousFloorReference {sulcus} ; a:side "{side}" .',
                      f'{sulcus} a a:OsseousBoundaryReference ; rdfs:label "Sulcus carpi, the carpal arch" ; a:anatomicalCounterpart <{OSSEOUS_CONCAVITY}> .',
                      f'{tunnel} a:fmaReference <{FMA}42352> ; a:uberonReference <{UBO}0035038> .',
                      f'{iri(side+"-long-head-biceps")} a:fmaParentMuscleReference <{FMA}37670> ; a:uberonParentMuscleReference <{UBO}0001507> .',
                      f'<{m.CAVITIES[1]}> a:registeredIn {bursa} .'))
        facts.append(f'{iri(side+"-flexor-pollicis-longus")} a:ensheathedBy {polar} .')
        facts.append(f'{polar} a:adjacentTo {bursa} .')
        facts.append(f'{iri(side+"-median-nerve")} a:adjacentTo {bursa} .')
        for content in (bursa,polar,iri(side+"-median-nerve")):
            facts.append(f'{content} a:deepTo {roof} ; a:partOf {tunnel} .')
        for number,(digit,_,_,_) in enumerate(m.DIGITS,1):
            for tendon in ("fdp","fds"):
                facts.append(f'{iri(f"{side}-{tendon}-{digit}")} a:ensheathedBy {bursa} .')
            for i in range(1,6):
                pulley=iri(f"{side}-{digit}-annular-pulley-A{i}")
                facts.append(f'{pulley} a:serialOrder {i} ; a:registeredOver "{"shaft" if i in (2,4) else "joint and volar plate level"}" .')
        for kind,target,contents in zip(m.KINDS,m.CAVITIES,m.CONTENTS):
            name=f"{side}-{kind}"
            a=iri("section-"+name+"-interface")
            b=iri("section-"+name+"-contents")
            d=",".join(A.fmt(v) for v in m.plane(kind))
            facts.extend((f'{a} a a:NamedLumenSection ; a:sectionLumen <{target}> ; a:sameCoordinateSection {b} ; a:plane "{d}" .',
                          f'{b} a a:IntactTendonSection ; a:sectionTissue <{contents}> ; a:plane "{d}" .'))
    for name,plane in m.CONTROL_PLANES:
        d=",".join(A.fmt(v) for v in plane)
        facts.append(f'{iri("section-"+name)} a a:MorphologySection ; a:plane "{d}" .')
    joints=m.rig_spec()
    for name,joint,point in m.landmarks():
        xyz=",".join(A.fmt(v*.001) for v in point)
        facts.append(f'{iri(name)} a a:RegisteredTendonAnchor ; a:anchorFor {iri(joints[joint][0])} ; a:meshCoordinateMetres "{xyz}" .')
    facts.extend(f'<{root}> dct:references <{url}> .' for url,_ in LITERATURE)
    return rights,"\n".join(facts)+"\n"


def prepare():
    C.mkdir(parents=True,exist_ok=True)
    vocabulary=[]
    for iri,label,vault in TERMS:
        cmd=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}"
        raw=m.W.native(C,["sparql","--vault",vault,"--query",cmd,"--format","json","--limit",1000])
        bindings=json.loads(raw.stdout)["bindings"]
        assert any(r["?label"].removesuffix("@en").strip('"').lower()==label for r in bindings),(iri,bindings)
        vocabulary.append({"iri":iri,"label":label,"vault":A.pin(vault),"verifiedBindings":bindings})
    rights,facts=graph()
    shape=PREFIX+"""a:CavityShape a sh:NodeShape ; sh:targetClass a:AnatomicalCavity ; sh:property a:Owner, a:Identity, a:Occupancy .
a:Owner sh:path a:partOf ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:Identity sh:path a:compartmentIdentity ; sh:minCount 1 ; sh:maxCount 1 .
a:Occupancy sh:path a:compartmentOccupancy ; sh:minCount 1 ; sh:maxCount 1 .
a:CutShape a sh:NodeShape ; sh:targetClass a:NamedLumenSection ; sh:property a:Target, a:Companion .
a:Target sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:Companion sh:path a:sameCoordinateSection ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
"""
    manifest=f"""schema: yaml-ld-q42/v2
id: "{m.ASSET}"
copyright: "{A.RIGHTS}"
license: "{A.LICENSE}"
license_iri: "{A.LICENSE_IRI}"
units: metre
geometry:
  primary: export/{m.stem('whole')}.10d
  field: export/{m.stem('whole')}.sdfb
  resolutions: [56, 48]
multiscale_strata_l0_l6:
  L0: physical shape and sampled signed distance
  L1: native SKL2 joint ranges and registered anchor exercises
  L2: connective tissue interfaces and tendon passage
  L3: Outside teaching scope
  L4: gross muscle origin, insertion, belly and tendon morphology
  L5: Outside teaching scope
  L6QuantumPhysics: Outside teaching scope
"""
    docs={"element.n3":PREFIX+rights+facts,"element.shacl.ttl":shape,"manifest.q42.yaml":manifest,
          "element.shex":f"PREFIX a: <{NS}>\n<AnatomicalCavity> {{ a:partOf IRI ; a:compartmentIdentity . ; a:compartmentOccupancy . }}\n",
          "partonomy-rules.n3":PREFIX+"{ ?p a:partOf ?s . ?s a:partOf ?r . } => { ?p a:regionalPartOf ?r . } .\n",
          "rights/authorship.n3":PREFIX+rights,"species.md":"# Upper limb muscle and tendon reference\n\n"+SCOPE+"\n\n"+OPEN+"\n\n"+
          "\n".join(f"- [{label}]({url})" for url,label in LITERATURE)+"\n"}
    for key,value in docs.items():
        A.write_text(C/key,A.HEADER+value)
    A.write_json(C/"source-register.json",{**A.RIGHTS_JSON,"ontology":vocabulary,"literature":[{"url":u,"label":v} for u,v in LITERATURE],
       "goldenTemplate":A.pin(m.GOLD),"synth":A.pin(A.SYNTH)})
    result=[]
    for stem in ("element",m.SLUG):
        path=C/(stem+".q42")
        if not path.exists():
            m.W.native(C,["compile","--source",C/"element.n3","--out",path,"--format","n3"],C/(stem+"-compile.log"))
        cmd=f"SELECT ?s ?role WHERE {{ ?s <{NS}compartmentOccupancy> ?role }}"
        raw=m.W.native(C,["sparql","--vault",path,"--query",cmd,"--format","json","--limit",1000])
        bindings=json.loads(raw.stdout)["bindings"]
        assert {r["?s"].strip("<>") for r in bindings}==set(m.CAVITIES)
        cmd=(f"SELECT ?canal ?roof ?bursa WHERE {{ ?canal <{NS}roofedBy> ?roof . ?canal <{NS}osseousFloorReference> ?floor . "
             f"?floor <{NS}anatomicalCounterpart> <{OSSEOUS_CONCAVITY}> . <{m.CAVITIES[1]}> <{NS}registeredIn> ?bursa . "
             f"?bursa <{NS}partOf> ?canal }}")
        raw=m.W.native(C,["sparql","--vault",path,"--query",cmd,"--format","json","--limit",1000])
        carpal=json.loads(raw.stdout)["bindings"]
        assert len(carpal)==2,carpal
        result.append({"vault":A.pin(path),"registeredCavities":bindings,"crossJobOsseousCarpalTopology":carpal})
    assert result[0]["registeredCavities"]==result[1]["registeredCavities"]
    assert result[0]["crossJobOsseousCarpalTopology"]==result[1]["crossJobOsseousCarpalTopology"]
    A.write_json(C/"semantic-parity.json",{**A.RIGHTS_JSON,"parity":True,"vaults":result})


if __name__=="__main__":
    prepare()
