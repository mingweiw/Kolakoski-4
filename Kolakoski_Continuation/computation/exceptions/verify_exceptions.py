"""Integer interval checks for the reported loss from the five offending blocks."""
from csv import DictReader
from fractions import Fraction as F
from math import isqrt
from decimal import Decimal,getcontext
getcontext().prec=52
def size(h,p,a):
    word=[a]
    for level in range(h):
        color=1+((p>>level)&1)
        expanded=[]
        for x in word:
            expanded.extend([color]*x)
            color=3-color
        word=expanded
    return len(word)
def fmt(x):
    return f"{Decimal(x.numerator)/Decimal(x.denominator):.28g}"
power=10**36
rows=list(DictReader(open("exceptions.csv")))
scan=list(DictReader(open("../../checks/exact24.csv")))
assert [int(row['h']) for row in scan]==list(range(14,25))
for row in scan:
    h=int(row['h'])
    assert int(row['N'])==24 and int(row['blocks'])==3**(24-h)
    limit=int(row['cap_rhs_div_2h'])
    assert limit==h*h*3**h//2**h
    r=[z for z in rows if int(z['H'])==h]
    assert len(set(z['block'] for z in r))==int(row['violating_blocks'])
    if r: assert max(int(z['m_squared_L']) for z in r)==int(row['max_m_squared_L'])>limit
    else: assert int(row['max_m_squared_L'])<=limit
assert len(rows)==5
intervals=[]
site_incidence=number=0
mean_lo=mean_hi=F(0)
loss=[]
for row in rows:
    d={k:int(v) for k,v in row.items() if k not in ('copy_drivers','block_deficit_term','harmonic_loss_term')}
    H=d['H'];D=2*3**H
    assert d['start']==d['block']*D and d['stop']==d['start']+D
    assert not any(s<d['stop'] and d['start']<e for s,e in intervals)
    intervals.append((d['start'],d['stop']))
    m,L=d['m'],d['L']
    assert size(H,d['phase'],d['digit'])==L
    for end in ('first','last'):
        assert d['phase']!=d[end+'_phase']
    left=size(H,d['first_phase'],d['first_digit'])
    right=size(H,d['last_phase'],d['last_digit'])
    assert 0<d['first_offset']<left and 0<d['last_stop_offset']<right
    copies=list(map(int,row['copy_drivers'].split()))
    assert len(copies)==m and sorted(set(copies))==copies
    assert d['first_driver']<copies[0]<copies[-1]<d['last_driver']
    assert d['offset_begin']==0 and d['offset_end']==L and d['address_count']==L
    assert d['site_incidence']==m*L
    assert d['m_squared_L']==m*m*L>d['cap_threshold_floor']==H*H*3**H//2**H
    num,den=H*H*3**H,L*2**H
    a=isqrt(power**2*num//den)
    assert a*a*den<=power**2*num<(a+1)**2*den
    lo=F(L*(m*power-a-1),D*power)
    hi=F(L*(m*power-a),D*power)
    assert 0<lo<hi
    assert abs(F(row['block_deficit_term'])-lo)<F(1,10**19)
    assert abs(F(row['harmonic_loss_term'])-lo/H)<F(1,10**20)
    loss.append((lo/H,hi/H))
    mean_lo+=lo/H/3**(24-H)
    mean_hi+=hi/H/3**(24-H)
    number+=L
    site_incidence+=m*L
    print(H,d['block'],f'first [{d["first_offset"]},{left}), last [0,{d["last_stop_offset"]}) of {right}', f'loss {fmt(lo)}')
idx=max(range(len(loss)),key=lambda i:loss[i][0])
assert all(i==idx or y<loss[idx][0] for i,(x,y) in enumerate(loss))
base=sum(F(1,h) for h in range(14,25))
print(number,'addresses and',site_incidence,'site incidences')
print('worst loss',fmt(loss[idx][0]))
print('mean harmonic loss',fmt(mean_lo))
print('minimum harmonic credit',fmt(base-loss[idx][1]))
assert F('0.59581830591792543')<base-loss[idx][1]<base-loss[idx][0]<F('0.59581830591792545')
