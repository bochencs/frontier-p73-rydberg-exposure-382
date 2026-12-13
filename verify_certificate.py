import sys
if not __debug__:
    raise SystemExit('Optimized Python is not supported')

import json
from math import lcm
from pathlib import Path
from algebra import F, bar, blocks, cost, count, drift, exposure, norm, product, storage, terminal

def require(condition, message):
    if not condition:
        raise ValueError(message)

def integers(row, length):
    require(type(row) is list and len(row)==length and all(type(num) is int for num in row), 'invalid integer vector')
    return row

def accumulate(out, poly, scale):
    if scale:
        for key, val in poly.items():
            out[key]=out.get(key,0)+scale*val

def square_table(groups):
    table=[]
    common=1
    for group in groups:
        for pos,right in enumerate(group):
            for left in group[:pos+1]:
                poly=product(bar(left),right)
                common=lcm(common,*(value.denominator for value in poly.values()))
                table.append((1 if left==right else 2,poly))
    entries=[[(key,int(value*common)*mult) for key,value in poly.items()] for mult,poly in table]
    return common,entries

def subtract_squares(out, encoded, groups, denominator, table):
    common,entries=table
    integers(encoded, len(entries))
    offset=0
    summed={}
    for group in groups:
        rows=[]
        for pos in range(len(group)):
            row=encoded[offset:offset+pos+1]
            rows.append(row)
            for other in rows:
                dot=sum(val*row[idx] for idx,val in enumerate(other))
                for key,weight in entries[offset]:
                    summed[key]=summed.get(key,0)+dot*weight
                offset+=1
    accumulate(out,summed,F(-1,common*denominator**2))

def verify(doc, report=True):
    require(type(doc['cap']) is str,'cap must be a rational string')
    cap=F(doc['cap'])
    cells,order,den,rootden=integers(doc['dimensions'],4)
    graded=doc.get('graded',False)
    require(type(graded) is bool,'invalid partition flag')
    require(cap>F(18,5) and min(cells,order,den,rootden)>0,'invalid parameters')
    basis=storage(8)
    groups=list(blocks(4))
    table=square_table(groups)
    require(norm==(F(1),F(8,9),F(48,49)), 'wrong normalization')
    require(cost=={(3,9):F(3,8),(4,10):F(1,3),(5,11):F(6,49)}, 'wrong exposure')
    factor_bound=F(9,8)
    for idx,weight in enumerate(norm):
        require(factor_bound*weight>=1 and 8*factor_bound*cost[idx+3,idx+9]>=1,'invalid factor bound')
    for term in basis:
        require(sum((idx%3+1)*(1 if idx<6 else -1) for idx in term)==0,'nonzero phase weight')
        require(sum((idx%6>=3)*(1 if idx<6 else -1) for idx in term)==0,'nonzero drive weight')
    nodes=[[F(val,den) for val in integers(row,len(basis))] for row in doc['nodes']]
    require(len(nodes)==cells*order+1 and len(doc['squares'])==cells*(order+1),'invalid partition')
    for term,val in zip(basis,nodes[-1]):
        require(not val or sum(idx in (1,4,7,10) for idx in term)%2,'midpoint not odd')
    initial=sum(val for term,val in zip(basis,nodes[0]) if not count(term))
    endpoint=-sum(terminal(term)*(-1)**sum(idx in (1,4,7,10) for idx in term)*val for term,val in zip(basis,nodes[0]))
    require(endpoint==-initial,'wrong terminal sign')
    derivatives=list(map(drift,basis))
    rates=list(map(exposure,basis))
    worst=F(0)
    clock=F(0)
    for cell in range(cells):
        width=cap/(2*cells)
        if graded:
            width*=F(cells+2*cell+1,2*cells)
        clock+=width
        local=nodes[cell*order:cell*order+order+1]
        maximum=F(0)
        for pos,node in enumerate(local):
            residual=dict(cost)
            for idx,val in enumerate(node):
                slope=F(0)
                if pos:
                    slope+=pos*(val-local[pos-1][idx])
                if pos<order:
                    slope+=(order-pos)*(local[pos+1][idx]-val)
                accumulate(residual,derivatives[idx],-val)
                accumulate(residual,rates[idx],-slope/width)
            subtract_squares(residual,doc['squares'][cell*(order+1)+pos],groups,rootden,table)
            error=F(0)
            for term,val in residual.items():
                if val:
                    require(2<=count(term)<=len(term)<=8,'unabsorbable residual: '+str(term))
                    error+=abs(val)*8*factor_bound**4
            maximum=max(maximum,error)
        worst=max(worst,maximum)
        if report:
            print('Half-cell',cell+1,'exact residual cost multiplier <=',upper(maximum))
    require(clock==cap/2,'wrong clock length')
    margin=endpoint-initial-cap*(1+worst)
    if report:
        print('Integer square blocks:',len(groups)*len(doc['squares']))
        print('Reflected terminal value at full clock:',endpoint)
        print('Midpoint odd; all shared Bernstein knots continuous')
        print('Separation margin >=',-upper(-margin))
    require(margin>0,'insufficient separation')
    return cap

def upper(value):
    return F(-(-value*10**10//1),10**10)

if __name__=='__main__':
    result=verify(json.loads(Path(__file__).with_name('certificate.json').read_text()))
    print('VERIFIED: exposure >',result)
