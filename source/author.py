# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Direct native bilateral upper-limb muscle, tendon and hand compartments."""
import importlib.util
from functools import lru_cache
from math import cos,pi,sin,sqrt
from concurrent.futures import ThreadPoolExecutor
import os
import sys
from pathlib import Path

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
RUN=HERE/os.getenv("W77_P3_NATIVE","native-a")
CANON=HERE/"canonical"
PATTERN=Path("C:/github/synth/production/anatomy-wave76/dig-stomach-rugae-arcades-r3/author.py")


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    result=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


prior=load("w76_verified_author",PATTERN)
q=prior.q
A=prior.a
W=prior.w
W.HERE=HERE
GOLD=q.GOLD
ASSET="urn:qualia:anatomy:medical-atlas:muscular:adult-reference:female-bilateral-pectoral-deltoid-rotator-cuff-brachial-forearm-compartments-and-intrinsic-thenar-hypothenar-lumbrical-interosseous-hand-muscles-skl2:r3"
SLUG=ASSET.split(":")[-2]
JOB="MUSC-UPPER"
PRODUCER="w77-p3-musc-upper-shoulder-to-intrinsic-hand"
CAVITIES=(ASSET+"#bicipital-intertubercular-synovial-sheath-lumen",ASSET+"#carpal-tunnel-common-flexor-synovial-sheath-lumen",ASSET+"#digital-fibro-osseous-A1-A5-pulley-tunnel-lumen")
TISSUE=ASSET+"#upper-limb-muscle-and-connective-wall"
CONTENTS=(ASSET+"#long-head-biceps-tendon-contents",ASSET+"#carpal-tunnel-intact-common-flexor-tendons",ASSET+"#digital-tunnel-intact-flexor-tendon-contents")
NEUTRAL=ASSET+"#unassigned-exact-control-interior"
HEADER=prior.HEADER
KINDS=("bicipital","carpal","digital")
SIDES=("left","right")
# Local coordinates are radial x, superior y, palmar z. Radii are metric mm.
DIGITS=(("index",14,-183,77),("middle",3.8,-185,85),("ring",-6.9,-184,80),("little",-17.0,-179,64))
FINGER_X=(5.9,2.2,-2.2,-6.05)
FDS=16.2
FDP=9.25
A_BANDS=((.028,.055),(.195,.139),(.432,.055),(.603,.095),(.804,.037))
BIC=((1,245,23,2.05,1.55),(1.1,236,24,2.02,1.52),(1.4,226,24.8,2.13,1.6),
     (1.6,215,25.1,2.23,1.65),(1.4,205,24.9,2.27,1.72),(.7,192,24.4,2.5,1.87),
     (1.0,177,23.2,6.0,5.2),(2.2,155,22.8,8.6,6.7),(1.8,130,22.0,8.55,6.2),
     (1.2,105,21,5.7,4.6),(3.7,83,19.1,2.9,2.4),(8.6,54,16.4,1.7,1.45),(10.1,44,12,1.1,1.0))


def rows():
    return [HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']


def welt(side,p):
    x,y,z=p
    scale=1.0 if side=="left" else .966
    x=128+.074*(255-y)+scale*x
    return (x if side=="left" else -x,y,z*scale+(0 if side=="left" else 1.1))


def lerp(a,b,t):
    return (1-t)*a+t*b


def oval(side,row,count=20):
    x,y,z,rx,rz=row
    r=[welt(side,(x+rx*sin(2*pi*k/count),y,z+rz*cos(2*pi*k/count))) for k in range(count)]
    return r if side=="left" else list(reversed(r))


def linear(keys,y):
    for a,b in zip(keys,keys[1:]):
        if a[1]>=y>=b[1]:
            alpha=(a[1]-y)/(a[1]-b[1])
            return tuple(lerp(u,v,alpha) for u,v in zip(a,b))
    raise ValueError((keys[0],keys[-1],y))


def clip(keys,top,bottom):
    assert keys[0][1]>=top>bottom>=keys[-1][1]
    return (linear(keys,top),*(k for k in keys if top>k[1]>bottom),linear(keys,bottom))


def ruled(id,rings,caps):
    xyz=lambda p:"["+",".join(A.fmt(v*.001) for v in p)+"]"
    packed=",".join("["+",".join(map(xyz,r))+"]" for r in rings)
    return A.loft_invoke(id,packed,interpolation="linear",samples=1,caps=caps)


def paths(draft,side,id,keys,count=20):
    if isinstance(draft,MeshDraft):
        draft.add(id,[oval(side,r,count) for r in keys])
        return id
    draft.append(ruled(id,[oval(side,r,count) for r in keys],True))
    return id


def sleeve(draft,side,id,keys,wall=.95,count=32):
    inside=[oval(side,r,count) for r in keys]
    outside=[oval(side,(*r[:3],r[3]+wall,r[4]+wall),count) for r in keys]
    if isinstance(draft,MeshDraft):
        draft.add(id,outside,inside)
        return id
    # Traverse the wall continuously across both cuff rims. The final ring
    # closes against the first in the same metric coordinates.
    draft.append(ruled(id,[*outside,*reversed(inside),outside[0]],False))
    return id


class MeshDraft:
    def __init__(self):
        self.parts={}

    def add(self,key,outer,inner=None):
        vertices=[p for ring in outer for p in ring]
        rings=len(outer)
        count=len(outer[0])
        span=rings*count
        faces=[]
        for row in range(rings-1):
            for i in range(count):
                j=(i+1)%count
                a,b=row*count+i,row*count+j
                faces.extend(((a,b,a+count),(b,b+count,a+count)))
        if inner is None:
            vertices.extend(tuple(sum(p[k] for p in ring)/count for k in range(3)) for ring in (outer[0],outer[-1]))
            for i in range(count):
                j=(i+1)%count
                faces.extend(((j,i,span),(span-count+i,span-count+j,span+1)))
        else:
            vertices.extend(p for ring in inner for p in ring)
            faces.extend((c+span,b+span,a+span) for a,b,c in faces[:])
            for i in range(count):
                j=(i+1)%count
                a,b=span-count+i,span-count+j
                faces.extend(((j,i,i+span),(j,i+span,j+span),(a,b,a+span),(b,b+span,a+span)))
        self.parts[key]=(vertices,faces)

def belly(x0,y0,z0,x1,y1,z1,rx,rz):
    nodes=[]
    for t,f in ((0,.15),(.13,.54),(.32,.85),(.55,1),(.73,.83),(.89,.41),(1,.12)):
        nodes.append((lerp(x0,x1,t),lerp(y0,y1,t),lerp(z0,z1,t),rx*f,rz*f))
    return tuple(nodes)


PROXIMAL={
 "pectoralis-major-sternocostal":(-111,235,27,-23,185,23,11,7),
 "pectoralis-major-clavicular":(-89,261,29,-23,208,30,10,5),
 "pectoralis-minor":(-90,222,13,-30,200,12,7,4),
 "deltoid-anterior":(19,248,17,17,139,11,6.1,5.7),
 "deltoid-middle":(29,254,1,21,133,1,8.4,8.4),
 "deltoid-posterior":(23,244,-20,23,137,-14,5.6,5.0),
 "supraspinatus":(-54,264,-7,11,247,-3,6.7,4.5),
 "infraspinatus":(-59,244,-22,8,229,-21,8.4,6.0),
 "teres-minor":(-48,220,-27,8,211,-25,5.4,4.3),
 "subscapularis":(-48,247,-8,-8,202,-7,8.1,4.7),
 "teres-major":(-42,189,-19,-14,152,-23,6.2,4.3),
 "short-head-biceps":(-14,236,21,-14,91,26,5.3,4.6),
 "coracobrachialis":(-17,219,11,-16,148,11,4.2,4.0),
 "brachialis":(-1,143,10,0,51,8,8.3,4.5),
 "triceps-long-head":(-7,210,-19,-5,64,-17,6.5,5.2),
 "triceps-lateral-head":(13,188,-18,10,72,-17,5.3,4.8),
 "triceps-medial-head":(-16,151,-10,-14,67,-10,4.0,3.5),
 "anconeus":(-17,75,-16,-18,48,-19,3.9,2.5),
}
FOREARM={
 "pronator-teres":(-14,58,20.4,15,15,21.5,4.0,2.6),
 "flexor-carpi-radialis":(16,39,17,14,-132,17,2.6,1.9),
 "flexor-carpi-ulnaris":(-14,42,13,-15,-123,14,4.4,4.1),
 "palmaris-longus":(.1,49,26.9,0,-128,25.4,3.2,1.6),
 "pronator-quadratus":(-11,-71,1,10,-99,1,3.8,2.8),
 "brachioradialis":(23,81,5,20,-106,5,4.4,4.1),
 "extensor-carpi-radialis-longus":(19,59,-4.2,16,-140,-4.8,3.2,2.5),
 "extensor-carpi-radialis-brevis":(10,47,-7.7,9,-143,-8.1,2.9,2.2),
 "extensor-carpi-ulnaris":(-19,55,-7,-21,-143,-7.0,2.9,2.7),
 "extensor-digiti-minimi":(-14,50,-19,-19,-191,-15,2.2,1.8),
 "supinator":(11,54,-1.3,10,20,-2.0,4.6,2.9),
 "abductor-pollicis-longus":(20,3,-11,27,-155,-3,2.1,1.7),
 "extensor-pollicis-brevis":(19,-19,-16,32,-199,-7.3,1.8,1.5),
 "extensor-pollicis-longus":(13,-18,-21,37,-228,-12.2,2.3,1.9),
 "extensor-indicis":(1,-16,-24,16,-201,-14.1,1.64,1.6),
}
INTRINSICS={
 "abductor-pollicis-brevis":(19,-129,10,31,-173,10.5,4.4,3.2),
 "flexor-pollicis-brevis":(16,-137,17.8,29,-181,15.6,3.1,2.0),
 "opponens-pollicis":(18,-130,4,28,-169,4,3.6,2.7),
 "adductor-pollicis":(10,-151,5,29,-183,5.4,3.1,2.0),
 "abductor-digiti-minimi":(-18,-129,8,-22,-178,9,3.2,2.6),
 "flexor-digiti-minimi-brevis":(-24,-131,12.2,-25,-181,13.6,2.5,1.8),
 "opponens-digiti-minimi":(-17,-137,2.4,-18,-176,3.7,2.8,2.0),
 "palmaris-brevis":(-18,-125,15,-26,-144,15.3,2.7,1.7),
}


def flexor(kind,number):
    if kind=="fpl":
        return ((12,45,4.1,1.75,1.7),(12,10,3.5,2.3,2.1),(12.8,-29,5.1,2.2,1.85),
          (12.1,-64,6.3,1.55,1.4),(13.2,-97,11.2,1.16,1.1),(13.2,-111,11.6,1.14,1.06),
          (13.5,-128,11.8,1.14,1.06),(16,-150,12.7,1.16,1.1),(28,-177,12.5,1.34,1.0),
          (33,-194,9.8,1.18,.96),(37,-221,7.6,.89,.78))
    name,home,mcp,length=DIGITS[number]
    slot=FINGER_X[number]
    stroma=FDP+(.55 if number==0 else 0) if kind=="fdp" else FDS
    centre_z=7.3 if kind=="fdp" else 10.25
    radius=1.24 if kind=="fdp" else 1.08
    y_stop=mcp-length*(.965 if kind=="fdp" else .548)
    # Individual FDP slips continue to the distal insertion. The displayed FDS
    # courses turn to a lateral insertion slip on the middle phalanx.
    tipx=home if kind=="fdp" else home+2.15
    tipz=centre_z if kind=="fdp" else 7.55
    points=[
      (slot*1.5,42,stroma,1.75,1.9),(slot*1.45,17,stroma,2.35,2.1),
      (slot*1.39,-19,stroma+.4,2.34,2.2),(slot*1.2,-49,stroma+.3,1.74,1.73),
      (slot*1.03,-84,stroma,1.27,1.34),(slot,-100,stroma,radius,radius*.88),
      (slot,-114,stroma,radius,radius*.88),(slot,-128,stroma,radius,radius*.88),
      (lerp(slot,home,.46),-149,lerp(stroma,centre_z,.62),radius,radius*.88),
      (home,mcp+3,centre_z,radius,radius*.88),(home,mcp-length*.24,centre_z,radius,radius*.88),
    ]
    if kind=="fdp":
        points.extend(((home,mcp-length*.57,centre_z-.2,1.05,.89),(home,mcp-length*.81,centre_z-.6,.99,.86)))
        tipz=6.1
    else:
        points.append((home+1.72,mcp-length*.44,9.02,.88,.79))
    points.append((tipx,y_stop,tipz,.60,.58))
    return tuple(points)


def median():
    return ((2,-86,20.8,.85,.83),(2,-101,21.8,1.06,.95),(2,-116,21.8,1.1,.96),
            (2.1,-129,21.6,1.06,.92),(2.25,-140,20.7,.91,.82))


def house(kind):
    if kind=="bicipital":
        return tuple((x,y,z,rx+1.48,rz+1.5) for x,y,z,rx,rz in clip(BIC,232,207))
    if kind=="carpal":
        return ((-.2,-100,12.75,9.5,6.85),(-.2,-105,12.75,9.4,6.8),(-.2,-112,12.75,9.4,6.8),
                (-.3,-120,12.7,9.5,6.85),(-.4,-128,12.65,9.6,6.9))
    if kind=="radial":
        return tuple((x,y,z,rx+.46,rz+.46) for x,y,z,rx,rz in clip(flexor("fpl",0),-100,-128))
    raise ValueError(kind)


def pulley(number,band):
    _,x,mcp,length=DIGITS[number]
    start,width=A_BANDS[band]
    samples=(start-width/2,start-width*.31,start,start+width*.31,start+width/2)
    z=8.9 if band<=2 else 7.25
    rx=3.34 if band<=2 else 2.63
    rz=3.52 if band<=2 else 2.30
    return tuple((x,mcp-length*t,z,rx*(1+.07*abs((t-start)/width)),rz) for t in samples)


def lumbrical(number):
    _,x,mcp,length=DIGITS[number]
    start=linear(flexor("fdp",number),mcp+41)
    flexor_at_belly=linear(flexor("fdp",number),mcp+30)
    return ((start[0]+start[3]+.27,start[1],start[2],.19,.22),
            (max(x+3.65,flexor_at_belly[0]+2.25),mcp+30,9.65,.82,.88),
            (x+5.12,mcp+17,9.4,.96,1.15),
            (x+5.28,mcp+8,7.2,.75,.86),
            (x+5.38,mcp-2.5,4.9,.51,.57),
            (x+4.05,mcp-7.5,.95,.42,.43),
            (x+3.15,mcp-10,-4.7,.37,.35),
            (x+1.46,mcp-13,-7.48,.20,.21))


def names(side,part):
    return side+"_"+part.replace("-","_")


def add_proximal(draft,side):
    parts=[paths(draft,side,names(side,key),belly(*frame)) for key,frame in PROXIMAL.items()]
    parts.append(paths(draft,side,names(side,"long-head-biceps"),BIC,24))
    parts.append(sleeve(draft,side,names(side,"bicipital-sheath"),house("bicipital"),1.08))
    return parts


def add_forearm(draft,side):
    parts=[paths(draft,side,names(side,key),belly(*frame),16) for key,frame in FOREARM.items()]
    for i,(digit,x,mcp,length) in enumerate(DIGITS):
        for kind in ("fdp","fds"):
            parts.append(paths(draft,side,names(side,kind+"-"+digit),flexor(kind,i),16))
        ext=((x*.59,40,-13,1.5,1.4),(x*.59,8,-14,2.1,2.0),(x*.63,-36,-13.4,2.17,2.02),
             (x*.68,-78,-12.0,1.2,1.0),(x*.73,-112,-11.7,1.1,.92),
             (x*.92,-151,-10.7,.95,.82),(x,mcp,-8.9,1.42,.93),
             (x,mcp-length*.29,-8.1,1.02,.82),(x,mcp-length*.74,-7.0,.8,.75))
        parts.append(paths(draft,side,names(side,"extensor-digitorum-"+digit),ext,16))
    parts.append(paths(draft,side,names(side,"flexor-pollicis-longus"),flexor("fpl",0),18))
    parts.append(paths(draft,side,names(side,"median-nerve"),median(),18))
    parts.append(sleeve(draft,side,names(side,"carpal-common-flexor-ulnar-bursa"),house("carpal"),.9))
    parts.append(sleeve(draft,side,names(side,"fpl-radial-bursa"),house("radial"),.4,20))
    flexor_roof=((.7,-101.5,23.45,12.5,.30),(.8,-105.0,23.55,15.1,.42),
                 (1.1,-113.0,23.60,15.3,.47),(1.4,-120.0,23.50,13.8,.33))
    parts.append(paths(draft,side,names(side,"flexor-retinaculum"),flexor_roof,28))
    retinaculum=((0,-101,-25.7,13.5,1.15),(0,-105,-25.9,16,1.3),(0,-113,-25.8,17.6,1.35),(0,-120,-25.5,15.2,1.05))
    parts.append(paths(draft,side,names(side,"extensor-retinaculum"),retinaculum,28))
    return parts


def add_hand(draft,side):
    parts=[paths(draft,side,names(side,key),belly(*coords),18) for key,coords in INTRINSICS.items()]
    apo=((0,-129,23.7,2.25,.75),(0,-139,23.0,6.8,.81),(0,-150,22.0,11.2,1.0),
         (-.3,-164,21.1,15.5,1.0),(-.1,-176,20.2,15.8,.61))
    parts.append(paths(draft,side,names(side,"palmar-aponeurosis"),apo,28))
    for i,(digit,x,mcp,length) in enumerate(DIGITS):
        muscle=lumbrical(i)
        parts.append(paths(draft,side,names(side,"lumbrical-"+str(i+1)),muscle,18))
        # Shallow skeletal datum does not occupy the tendon tunnels.
        met=((x*.72,-129,-3.4,2.0,2.0),(x*.83,-142,-3.6,2.45,2.35),
             (x*.95,mcp+10,-3.4,2.42,2.40),(x,mcp+3,-3.35,2.85,2.62))
        parts.append(paths(draft,side,names(side,"metacarpal-"+digit),met,16))
        # The three short bone references situate sheath rings relative to the volar plates and shaft.
        for j,(lo,hi) in enumerate(((.02,.40),(.445,.77),(.815,.985))):
            p=tuple((x,mcp-length*(lo+(hi-lo)*z),-3.8,(2.5 if j==0 else 2.17)*d,(2.6 if j==0 else 2.13)*d)
                    for z,d in ((0,.75),(.16,.96),(.51,1),(.83,.94),(1,.72)))
            parts.append(paths(draft,side,names(side,f"{digit}-phalanx-{j+1}"),p,14))
        for band in range(5):
            p=pulley(i,band)
            parts.append(sleeve(draft,side,names(side,f"{digit}-annular-pulley-A{band+1}"),p,.72,24))
    for i,x in enumerate((17.6,9.1,-1.5,-12.0),1):
        p=belly(x*.68,-132,.63,x+.8,-173,.40,1.9,1.31)
        parts.append(paths(draft,side,names(side,"dorsal-interosseous-"+str(i)),p,18))
    for i,x in enumerate((10.4,-3.8,-13.2),1):
        p=belly(x*.68,-138,3.9,x+.6,-176,4.7,1.67,1.36)
        parts.append(paths(draft,side,names(side,"palmar-interosseous-"+str(i)),p,18))
    return parts


def make_side(draft,side):
    groups=(add_proximal(draft,side),add_forearm(draft,side),add_hand(draft,side))
    for k,parts in zip(("shoulder_arm","forearm","hand"),groups):
        draft.extend(A.as_mesh(side+"_"+k,parts))
    draft.extend(A.as_mesh(side+"_whole",tuple(side+"_"+k for k in ("shoulder_arm","forearm","hand"))))
    return groups


def gross(draft):
    for side in SIDES:
        make_side(draft,side)
    draft.extend(A.as_mesh("whole",tuple(side+"_whole" for side in SIDES)))


def region_geometry(draft,side,kind,mode):
    if kind=="digital":
        keys=pulley(0,1)
    else:
        keys=house(kind)
    thickness=1.08 if kind=="bicipital" else .9 if kind=="carpal" else .72
    circumference=24 if kind=="digital" else 32
    if mode=="interface":
        return sleeve(draft,side,"regional",keys,thickness,circumference)
    top=keys[0][1]
    bottom=keys[-1][1]
    if kind=="bicipital":
        contents=[("long_biceps",clip(BIC,top,bottom),24)]
    elif kind=="carpal":
        contents=[(f"{mode}{i}{j}",clip(flexor(mode,i),top,bottom),16)
                  for j,mode in enumerate(("fdp","fds")) for i in range(4)]
    else:
        contents=[(kind+"_"+role,clip(flexor(role,0),top,bottom),16) for role in ("fdp","fds")]
    components=[paths(draft,side,k,p,count) for k,p,count in contents]
    if mode=="populated":
        components.append(sleeve(draft,side,"populated_wall",keys,thickness,circumference))
    draft.extend(A.as_mesh("regional",components))
    return "regional"


def plane(kind):
    y={"bicipital":219.30,"carpal":-112.70,"digital":DIGITS[0][2]-DIGITS[0][3]*.193}[kind]
    return (0,1,0,-.001*y)


CONTROL_PLANES=(
  ("coronal-shoulder-to-intrinsic-hand",(0,0,1,-.0084)),
  ("axial-metacarpal-thenar-hypothenar-interossei",(0,1,0,.1531)),
  ("axial-forearm-flexor-extensor-compartments",(0,1,0,.0123)),
)


def raw(scope="whole"):
    draft=rows()
    if scope=="whole":
        gross(draft)
        meshes=["whole",*(side+"_"+k for side in SIDES for k in ("shoulder_arm","forearm","hand"))]
    else:
        make_side(draft,scope)
        meshes=[scope+"_"+key for key in ("whole","shoulder_arm","forearm","hand")]
    refs={}
    for key in meshes:
        draft.append(A.compile_mesh(key+"_asset",key,ASSET+"#"+key.replace("_","-")))
        refs[key+".10d"]=key+"_asset"
    return W.produce(RUN/("geometry" if scope=="whole" else "geometry-"+scope),A.file_bank(draft,refs))


def stem(scope):
    return SLUG if scope=="whole" else scope+"-registered"


def rig_spec():
    data=[("bilateral-musculotendon-chart",None)]
    for side in SIDES:
        base=len(data)
        data.extend(((side+"-scapulohumeral",0),(side+"-bicipital-groove",base),(side+"-elbow",base),
                     (side+"-wrist",base+2),(side+"-thumb-opposition",base+3),
                     (side+"-thenar",base+4),(side+"-hypothenar",base+3),
                     (side+"-intrinsic-interossei",base+3)))
        data.extend((side+"-"+digit+"-flexion",base+3) for digit,_,_,_ in DIGITS)
    data.extend(((CAVITIES[0],2),(CAVITIES[1],4),(CAVITIES[2],9)))
    return data


def landmarks():
    for offset,side in enumerate(SIDES):
        base=1+12*offset
        for key,joint,series,count,end in (("biceps-labral-origin",base+1,BIC,24,0),
            ("biceps-radial-tuberosity-insertion",base+2,BIC,24,-1),
            ("thumb-distal-flexor-insertion",base+4,flexor("fpl",0),18,-1)):
            yield side+"-"+key,joint,oval(side,series[end],count)[0]
        for i,(digit,_,_,_) in enumerate(DIGITS):
            for kind in ("fdp","fds"):
                yield f"{side}-{digit}-{kind}-distal-insertion",base+8+i,oval(side,flexor(kind,i)[-1],16)[0]
            for relation,end in (("fdp-radial-origin",0),("extensor-expansion-insertion",-1)):
                yield f"{side}-lumbrical-{i+1}-{relation}",base+8+i,oval(side,lumbrical(i)[end],18)[0]


def rig():
    joints=[]
    for id,parent in rig_spec():
        iri=id if id.startswith("urn:") else ASSET+"#"+id
        link="" if parent is None else f"parent:{parent},"
        flex=.45 if "flexion" in id else .16 if parent is not None else 0
        joints.append(f'{{iri:"{iri}",{link}swing_twist_rad:[{flex},{flex},0,0],solver_regime:0,'
                      'bone_length_m:0,epistemic_tier:6,observation_method:0,confidence_q8:162,flags:0,provenance_assertion_idx:0}')
    closures=[]
    for name,joint,xyz in landmarks():
        point=[round(d*.001,10) for d in xyz]
        closures.append(f'{{iri:"{ASSET}#{name}",joint_a:0,joint_b:{joint},closure_type:0,anchor_a_m:{point},anchor_b_m:{point},'
                        'stiffness_n_m:9.0,damping_n_s_m:0.32,rest_angle_rad:0.0,tolerance_m:0.0001,provenance_word:0}')
    return ('let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+",".join(joints)+
            '],loop_closures:['+",".join(closures)+']});')


def field(scope):
    draft=rows()
    if scope=="whole":
        gross(draft)
        mesh="whole"
        tissue=TISSUE
        target=NEUTRAL
        planes=CONTROL_PLANES
    else:
        side,kind,mode=scope.split("-")
        mesh=region_geometry(draft,side,kind,mode)
        index=KINDS.index(kind)
        tissue=CONTENTS[index] if mode=="contents" else TISSUE
        target=CAVITIES[index] if mode=="interface" else NEUTRAL
        planes=((scope,plane(kind)),)
    draft.append(f'let sealed=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",'
                 f'{{mesh:{mesh},entity_iri:"{ASSET}",wall_iri:"{tissue}",lumen_iri:"{target}",'
                 f'resolution:{56 if scope=="whole" else 48},padding:0.003,narrow_band_voxels:4.0}});')
    asset="sealed.asset"
    if scope=="whole":
        draft.append(rig())
        asset="rigged.container_10d"
    name=stem(scope)
    refs={name+".10d":asset,name+".sdfb":"sealed.field"}
    for i,(k,cut) in enumerate(planes):
        draft.append(f'let result_{i}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{asset},plane_abcd:{list(cut)}}});')
        refs["sections/"+k+".json"]=f"result_{i}.descriptor"
    return W.produce(RUN/("field-"+scope),A.file_bank(draft,refs))


REGIONS=tuple(f"{side}-{k}-{mode}" for side in SIDES for k in KINDS for mode in ("interface","contents"))
POPULATED=tuple(f"{side}-{kind}-populated" for side in SIDES for kind in KINDS)


if __name__=="__main__":
    if "probe" in sys.argv:
        print(raw(sys.argv[2] if len(sys.argv)>2 else "whole"),flush=True)
    if "field" in sys.argv:
        opts=sys.argv[sys.argv.index("field")+1:] or ("whole",*REGIONS)
        with ThreadPoolExecutor(max_workers=3) as pool:
            for name in pool.map(field,opts):
                print(name,flush=True)

