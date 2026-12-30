"""First partials of the five preconditioned equations.
The 'bb' slot denotes d/dbb - d/dtt because the Laplacian defect
is the additional unknown. The 'tt' slot multiplies that defect.
The two potential columns are left separate until positivity is checked.
"""
import equations as e
keys=tuple(name+s for name in e.fields for s in e.suffixes)+('V','Vp')
data={}
for k,x in enumerate(e.rhs):
    v=e.reverse(x)
    for name in keys:
        data[k,name]=v[name] if not name.endswith('bb') else v[name]-v[name[:-2]+'tt']
out=list(data.values())
graph=e.tape(out)
if __name__=='__main__':
    from collections import Counter
    print(len(graph),Counter(n[1] for n in graph))
    for i in range(5):
        print(i,sum(x is not e.zero for (k,_),x in data.items() if k==i))
