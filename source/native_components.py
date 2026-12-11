# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Identify connected components in an exact decoded native mesh."""
from collections import defaultdict
from pathlib import Path
import sys

import author as m
from native_cap_audit import geometry


def component_bounds(path):
    points,faces,_,_=geometry(path)
    parent=list(range(len(points)))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i

    seen={}
    for i,p in enumerate(points):
        if p in seen:
            parent[i]=seen[p]
        else:
            seen[p]=i
    for a,b,c in faces:
        pa=root(a)
        parent[root(b)]=pa
        parent[root(c)]=pa
    grouped=defaultdict(list)
    for i,(a,_,_) in enumerate(faces):
        grouped[root(a)].append(i)
    native={}
    for ids in grouped.values():
        v=[points[k] for ix in ids for k in faces[ix]]
        native[ids[0]]=dict(faces=len(ids),first=ids[0],last=ids[-1],
                          bounds=tuple(fn(p[i] for p in v)*1000 for fn in (min,max) for i in range(3)))
    chart=m.MeshDraft()
    for side in m.SIDES:
        m.add_proximal(chart,side)
        m.add_forearm(chart,side)
        m.add_hand(chart,side)
    boxes={k:tuple(fn(p[i] for p in v)*1.0 for fn in (min,max) for i in range(3)) for k,(v,_) in chart.parts.items()}
    for item in native.values():
        item["part"]=min(boxes,key=lambda k:sum(abs(a-b) for a,b in zip(item["bounds"],boxes[k])))
    return native


if __name__=="__main__":
    by_component=component_bounds(Path(sys.argv[1]))
    wanted=list(map(int,sys.argv[2:]))
    for row in by_component.values():
        if not wanted or any(row["first"]<=i<=row["last"] for i in wanted):
            print(row)
