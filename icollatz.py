import numpy as np
from fractions import Fraction as fr
import sympy as sp
import itertools as it
import math
from functools import reduce

class Binary(sp.Symbol):
    def _eval_power(self, other):
        return self

def powerset(iterable):
    s = list(iterable)
    # combinations(s, r) generates all subsets of length r
    return it.chain.from_iterable(it.combinations(s, r) for r in range(len(s) + 1))

def is_iterable(obj):
    try:
        iter(obj)
        return True
    except TypeError:
        return False

def vfr(x,y=1):
    f = lambda z:fr(z,y)
    return np.vectorize(f)(x)

icollatz_vec_lr = lambda x:np.array((vfr((x-1),3),vfr(2*x)),dtype=object)

def icollatz_vec_ord(x):
    result = np.zeros(np.size(x)*2,dtype=object)
    result[0::2]=vfr((x-1),3)
    result[1::2]=vfr(2*x)
    return result

def icollatz_set_level(x,l=1):
    r=np.array(x).copy()
    for n in range(l):
        r=icollatz_vec_ord(r)
    return r

def icollatz_tree(x,l=5,pr=True,sv=False,mode='w+',name=None):
    if sv:
        if name is None:
            name=input('Enter file name: ')
            if name =='':
                name='mycollatztree'
        myfile = open(f'{name}.txt',mode)

    xx=np.array(x).copy()
    sets=[xx]

    for n in range(l):
        xx=icollatz_vec_ord(xx)
        sets.append(xx)

    ncmax=0
    for n in xx:
        ncthis=len(str(n))
        if ncthis>ncmax:
            ncmax=ncthis
    
    nclinemax=(ncmax+2)*len(xx)

    for s in sets:
        strings=[]
        if is_iterable(s):
            for f in s:
                strings.append(str(f))
        else:
            strings.append(str(s))
        line=' | '.join(strings)
        print(line.center(nclinemax,' ')) if pr else None
        myfile.write(line.center(nclinemax,' ')+'\n') if sv else None

    if sv:
        myfile.close()

    return

def icollatz_lefts(x,l=5,pr=True,sv=False,mode='w+',name=None):
    if sv:
        if name is None:
            name=input('Enter file name: ')
            if name =='':
                name='mycollatzlefts'
        myfile = open(f'{name}.txt',mode)

    xx=np.array(x).copy()
    sets=[xx]

    for n in range(l):
        sets.append(icollatz_vec_lr(xx)[0])
        xx=icollatz_vec_ord(xx)

    ncmax=0
    for n in xx:
        ncthis=len(str(n))
        if ncthis>ncmax:
            ncmax=ncthis
    
    nclinemax=(ncmax+2)*len(xx)

    for s in sets:
        strings=[]
        if is_iterable(s):
            for f in s:
                strings.append(str(f))
        else:
            strings.append(str(s))
        line=' | '.join(strings)
        print(line.center(nclinemax,' ')) if pr else None
        myfile.write(line.center(nclinemax,' ')+'\n') if sv else None

    if sv:
        myfile.close()

    return

def icollatz_rights(x,l=5,pr=True,sv=False,mode='w+',name=None):
    if sv:
        if name is None:
            name=input('Enter file name: ')
            if name =='':
                name='mycollatzrights'
        myfile = open(f'{name}.txt',mode)

    xx=np.array(x).copy()
    sets=[xx]

    for n in range(l):
        sets.append(icollatz_vec_lr(xx)[1])
        xx=icollatz_vec_ord(xx)

    ncmax=0
    for n in xx:
        ncthis=len(str(n))
        if ncthis>ncmax:
            ncmax=ncthis
    
    nclinemax=(ncmax+2)*len(xx)

    for s in sets:
        strings=[]
        if is_iterable(s):
            for f in s:
                strings.append(str(f))
        else:
            strings.append(str(s))
        line=' | '.join(strings)
        print(line.center(nclinemax,' ')) if pr else None
        myfile.write(line.center(nclinemax,' ')+'\n') if sv else None

    if sv:
        myfile.close()

    return

def icollatz_show_all(x,l=5,pr=True,sv=False,name=None):
    if sv:
        if name is None:
            name=input('Enter file name: ')
            if name =='':
                name='mycollatzall'
    
    icollatz_tree(x,l,pr,sv,'w+',name)
    icollatz_lefts(x,l,pr,sv,'a',name)
    icollatz_rights(x,l,pr,sv,'a',name)

    print('Collatz!')

    return

def ixs_values_level(x,l=5,bitflip=False):
    xx = icollatz_set_level(x,l) if l>0 else x
    ixs = []
    vals=[]

    i=1
    for f in xx:
        if f.denominator==1 and f.numerator != 0 and f.numerator != 2**l:
            ixs.append(2**l-i) if not bitflip else ixs.append(i)
            vals.append(int(f.numerator))
        i+=1
    
    return ixs[::-1],vals[::-1]

def list_binary_ixs(x,l=5):
    r=[]
    for n in range(l+1):
        if n>=3:
            r.append((n,[f'{el:07b}' for el in ixs_values_level(x,n)[0]]))
    return r

def find_level_coindex(x,s):

    notfound=True
    n=2
    while notfound:
        n+=1
        coixs, vals = ixs_values_level(s,n)
        if x in vals:
            l=coixs[vals.index(x)]
            notfound=False
            
    return n,l

def symb_icollatz_family(n,big=2,num=5,den=3,symb=False):

    big_n = big if not symb else sp.symbols(str(f"n{big}"))
    num_n = num if not symb else sp.symbols(str(f"n{num}"))
    den_n = den if not symb else sp.symbols(str(f"n{den}"))

    big = sp.symbols("big")
    num = sp.symbols("num")
    den = sp.symbols("den")

    alphas=[]
    bits = []

    ps = [list(subset) for subset in powerset(range(1,n+1))][1:]
    bars = [0]

    for i in range(1,n+1):
        bars.append(bars[-1]+math.comb(n,i))
        alphas.append(ps[bars[i-1]:bars[i]])
        bits.append(sp.symbols(f'b{i}',integer=True,positive=True))
    
    summands=[]

    summands.append(big**n)

    for k in range (1,n+1):
        summand=(-1)**k*big**(n-k)*(num**k/den**k)
        subsummand=0
        for l in alphas[k-1]:
            prod=1
            for index in l:
                prod*=bits[index-1]
            subsummand+=prod
        summand*=subsummand
        summands.append(summand)
    
    for j in range(1,n):
        alphasj=[]
        barsj=[0]
        psj = [list(subset) for subset in powerset(range(j+1,n+1))][1:]
        for i in range(1,n-j+1):
            barsj.append(barsj[-1]+math.comb(n-j,i))
            alphasj.append(psj[barsj[i-1]:barsj[i]])
        summand=-bits[j-1]
        subsummand=big**(n-j)*(1/den)
        for i in range(1,n-j+1):
            prod=((-1)**i)*(big**(n-j-i))*(num**i/den**(i+1))
            subsubsummand=0
            for l in alphasj[i-1]:
                subprod=1
                for index in l:
                    subprod*=bits[index-1]
                subsubsummand+=subprod
            prod*=subsubsummand
            subsummand+=prod
        summand*=subsummand
        summands.append(summand)

    summands.append(-bits[-1]*(1/den))

    result = reduce(lambda a,b:a+b,summands).expand().subs({big : big_n,num : num_n, den : den_n})
    K_exp = reduce(lambda a,b:a+b,[2**(n-i)*bits[i-1] for i in range(1,n+1)])
    return result, K_exp

def eval_symb(f,k,n):
    bits_values = list(map(lambda x: (int(x)), list(bin(k)[2:])))
    bits_values.reverse()
    while len(bits_values)<n:
        bits_values.append(0)
    bits_values.reverse()

    rep = {}
    for i in range(1,n+1):
        rep[Binary(f"b{i}",integer=True,negative=False)]=(bits_values[i-1])

    result = f.subs(rep)

    return result, bits_values

def symb_icollatz_family_summ(n,big=2,num=5,den=3,symb=False):

    n_n =     n #if not symb else sp.symbols(str(f"n{n}"),integer=True,positive=True)
    big_n = big if not symb else sp.symbols(str(f"n{big}"),integer=True,positive=True)
    num_n = num if not symb else sp.symbols(str(f"n{num}"),integer=True,positive=True)
    den_n = den if not symb else sp.symbols(str(f"n{den}"),integer=True,positive=True)

    #n   = sp.symbols("n")
    big = sp.symbols("big",integer=True,positive=True)
    num = sp.symbols("num",integer=True,positive=True)
    den = sp.symbols("den",integer=True,positive=True)
    one = sp.symbols("one",integer=True,positive=True)


    class bits(sp.Function):
        @classmethod
        def eval(cls,x):
            if isinstance(x,sp.Integer):
                return Binary(f"b{x+1}",integer=True,positive=True)

    i,j,k,l,m = sp.symbols("i j k l m",integer=True,positive=True)
    result=big**n+sp.Sum(((-one)**k)*((num**k/den**k))*(big**(n)/big**(k))*sp.binomial(sp.Sum(bits(m-1),(m,1,n)).doit(),k),(k,1,n))-sp.Sum(bits(j-1)*(sp.Sum(((-one)**i)*(big**(n)/big**(j)/big**(i))*((num**i)/(den**(i+1)))*sp.binomial(sp.Sum(bits(l-1),(l,j+1,n)).doit(),i),(i,0,n-j))),(j,1,n-1)).doit()-bits(n-1)/den
    
    result = result.subs({n:n_n,big : big_n,num : num_n, den : den_n,one:1}).doit()
    return result

def icollatz_family_onesum(n,k):
    bits_values = list(map(lambda x: (int(x)), list(bin(k)[2:])))
    bits_values.reverse()
    while len(bits_values)<n:
        bits_values.append(0)
    bits_values.reverse()

    b=np.array(bits_values)

    result=2**n
    for i in range(1,n+1):
        subsum=0
        for j in range(1,n-i+1+1):
            subsum+=int(b[j-1])*2**(n-j-i+1)*5**(i-1)*(math.comb(int(np.sum(b[j:])),i-1))
        result+=(-1)**i*fr(1,3**i)*(2**(n-i)*5**i*(math.comb(int(np.sum(b)),i))+(-1)**(i+1)*subsum)

    return result

#f,k=symb_icollatz_family(3,symb=True)
#eval_symb(f,1,3)
#eval_symb(f,2,3)
#f=symb_icollatz_family_summ(3,symb=True).doit()

#icollatz_family_onesum(8,33)

input()

#icollatz_show_all(1,11,True,True,'mycollatzall')