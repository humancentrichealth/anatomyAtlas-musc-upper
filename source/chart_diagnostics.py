# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Locate possible conflicting anatomical profiles for exact native replay."""
from collections import defaultdict
from itertools import combinations
from math import cos, pi, sin, sqrt
import author as m


class Profiles(m.MeshDraft):
    def add(self,key,outer,inner=None):
        def sample(ring):
            x,_,z=zip(*ring)
            return ((min(x)+max(x))/2,ring[0][1],(min(z)+max(z))/2,(max(x)-min(x))/2,(max(z)-min(z))/2)

        exterior=[sample(ring) for ring in outer]
        interior=[sample(ring) for ring in inner] if inner is not None else None
        self.parts[key]=(exterior,interior)


axes=[(cos(i*pi/16),sin(i*pi/16)) for i in range(32)]


def extent(row,axis):
    x,_,z,s,t=row
    u,v=axis
    c=x*u+z*v
    r=sqrt((s*u)**2+(t*v)**2)
    return c-r,c+r


def contains(inner,outer):
    return all(a>=c-.00001 and b<=d+.00001 for (a,b),(c,d) in zip(inner,outer))


if __name__=="__main__":
    p=Profiles()
    m.add_proximal(p,"left")
    m.add_forearm(p,"left")
    m.add_hand(p,"left")
    overlaps=defaultdict(list)
    for y in range(-270,270):
        sections={k:(m.linear(out,y),m.linear(inside,y) if inside else None) for k,(out,inside) in p.parts.items() if out[0][1]>=y>=out[-1][1]}
        for a,b in combinations(sections,2):
            out_a,in_a=sections[a]
            out_b,in_b=sections[b]
            if abs(out_a[0]-out_b[0])>=out_a[3]+out_b[3] or abs(out_a[2]-out_b[2])>=out_a[4]+out_b[4]:
                continue
            ex_a=[extent(out_a,i) for i in axes]
            ex_b=[extent(out_b,i) for i in axes]
            if any(hi2<lo or hi<lo2 for (lo,hi),(lo2,hi2) in zip(ex_a,ex_b)):
                continue
            if (in_a and contains(ex_b,[extent(in_a,i) for i in axes])) or (in_b and contains(ex_a,[extent(in_b,i) for i in axes])):
                continue
            overlaps[a,b].append(y)
    for (a,b),ys in sorted(overlaps.items(),key=lambda item:-len(item[1])):
        print(a.removeprefix("left_"),b.removeprefix("left_"),min(ys),max(ys),len(ys))
