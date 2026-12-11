# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exercise signed tendon glide on registered left and right landmark meshes."""
import author as m


def export():
    draft=m.rows()
    bank={}
    for side,onset,travel in (("left",.10,.0016),("right",.18,.00145)):
        for tissue,key,series,span in (
            ("bicipital","proximal",m.BIC,(228,210)),
            ("carpal","common-flexor",m.flexor("fdp",1),(-104,-122)),
            ("digital","index-A2",m.flexor("fdp",0),(-194,-201)),
        ):
            source=m.clip(series,*span)
            for phase,at in (("rest",onset-.01),("glide",onset+.07),("recovered",onset+.20)):
                token=f"joint_{side}_{tissue}_{phase}"
                draft.append(f'''let {token}_track=capability.invoke("hypermedia.kinetics.evaluate_nla_channelbag",{{
                  strips:[{{name:"glide",start_time:{onset},end_time:{onset+.10},weight:1.0,blend_mode:"replace",
                    transition:"linear",start_val:[0.0,0.0,0.0],end_val:[0.0,{travel},0.0]}},
                  {{name:"return",start_time:{onset+.10},end_time:{onset+.19},weight:1.0,blend_mode:"replace",
                    transition:"linear",start_val:[0.0,{travel},0.0],end_val:[0.0,0.0,0.0]}}],eval_time:{at}}});''')
                rings=[]
                for r in source:
                    vertices=[]
                    for x,y,z in m.oval(side,r,20):
                        xyz=(m.A.fmt(x*.001),f"({m.A.fmt(y*.001)}+{token}_track.evaluated_value[1])",m.A.fmt(z*.001))
                        vertices.append("["+",".join(xyz)+"]")
                    rings.append("["+",".join(vertices)+"]")
                draft.append(m.A.loft_invoke(token,",".join(rings),interpolation="linear",samples=1,caps=True))
                name=f"{side}-{key}-{phase}"
                draft.append(m.A.compile_mesh(token+"_asset",token,m.ASSET+"#"+name))
                bank[f"actuator-witness/{name}.10d"]=token+"_asset"
    return m.W.produce(m.RUN/"native-actuator",m.A.file_bank(draft,bank))


if __name__=="__main__":
    print(export(),flush=True)
