from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement

scale = (F(1), F(3,2), F(7,4))
norm = tuple((idx+1)/val**2 for idx,val in enumerate(scale))
cost = {(idx+3,idx+9):weight*norm[idx]/8 for idx,weight in enumerate((3,3,1))}

def bar(term):
    return tuple(sorted((idx+6)%12 for idx in term))

def real(term):
    return min(term,bar(term))

@cache
def reduce_term(term):
    for idx in range(3):
        if idx in term and idx+6 in term:
            rest=list(term)
            rest.remove(idx)
            rest.remove(idx+6)
            out=defaultdict(F,reduce_term(tuple(rest)))
            for key,val in reduce_term(tuple(sorted(rest+[idx+3,idx+9]))).items():
                out[key]-=norm[idx]*val
            return dict(out)
    return {real(term):F(1)}

def product(left,right):
    return reduce_term(tuple(sorted(left+right)))

def drift(term):
    out=defaultdict(F)
    for pos,idx in enumerate(term):
        sec=idx%3
        target,coeff=(idx+3,-(sec+1)/scale[sec]/2) if idx%6<3 else (idx-3,scale[sec]/2)
        for key,val in product(term[:pos]+term[pos+1:],(target,)).items():
            out[key]+=coeff*val
    return dict(out)

def exposure(term):
    return {next(iter(product(term,key))):val for key,val in cost.items()}

def count(term):
    return sum(idx%6>=3 for idx in term)

def monomials(degree):
    for size in range(degree+1):
        for term in combinations_with_replacement(range(12),size):
            if any(idx in term and idx+6 in term for idx in range(3)):
                continue
            charge=sum((idx%3+1)*(1 if idx<6 else -1) for idx in term)
            excited=sum((idx%6>=3)*(1 if idx<6 else -1) for idx in term)
            yield term,charge,excited

def storage(degree):
    return [term for term,charge,excited in monomials(degree) if not charge and not excited and term==real(term)]

def blocks(degree):
    groups=defaultdict(list)
    for term,charge,excited in monomials(degree):
        if count(term) and charge>=0 and (charge or excited>=0):
            groups[charge,excited].append(term)
    for (charge,excited),group in groups.items():
        other=groups.get((charge,excited+1),[])
        if other or (charge,excited-1) not in groups:
            yield group+other

def terminal(term):
    return 0 if count(term) else (-1)**(term.count(1)+term.count(7))
