"""Offline certificate for Burrau's three-body problem. Python integers only.
All bounds have explicit scales. A failed test raises, even under python -O.
Coordinates a=q1-q3, b=q2-q3. Independent time variable u in [0,1].
"""
from math import isqrt
from fractions import Fraction as Q
import json,sys

BITS, N, M = 352, 124, 24
S, D = 1 << BITS, 1 << 48
DIV = 26
ROWS = ((-8, -4, -4), (-3, -9, 3))
def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def up(x,y):
    return -(-x//y)

def norm(p):
    return sum(map(abs,p))

def tail(p,q,n):
    """Bound l1 norm of degrees strictly above n of a scalar product."""
    a = norm(q[n+1:])
    b = a*abs(p[0])
    for i in range(1,len(p)):
        j = n+1-i
        if 0 <= j < len(q):
            a += abs(q[j])
        b += a*abs(p[i])
    return b

def dotcoef(x,y,n):
    return sum(x[k]*y[n-k] for k in range(n+1))

def square(x,n):
    return 2*sum(x[k]*x[n-k] for k in range((n+1)//2)) + (0 if n&1 else x[n//2]**2)

def polynomial(q,v,H):
    # r=(a_x,a_y,b_x,b_y,(a-b)_x,(a-b)_y), scaled by S.
    p=[[x,H*w//D] for x,w in zip(q,v)]
    p.extend([[p[j][i]-p[j+2][i] for i in (0,1)] for j in (0,1)])
    pairs=[(p[j],p[j+1],[],[]) for j in (0,2,4)]
    for n in range(N+1):
        f=[]
        for x,y,z,g in pairs:
            z.append(square(x,n)+square(y,n))
            if n==0:
                g.append(isqrt(H**4*S**8//(D**4*z[0]**3)))
            else:
                g.append(-sum((2*n+k)*z[k]*g[n-k] for k in range(1,n+1))//(2*n*z[0]))
            f.extend((dotcoef(x,g,n),dotcoef(y,g,n)))
        c=(n+1)*(n+2)*S
        for i,(l,m,r) in enumerate(ROWS):
            for j in (0,1):
                p[2*i+j].append((l*f[j]+m*f[j+2]+r*f[j+4])//c)
        for j in (0,1):
            p[j+4].append(p[j][-1]-p[j+2][-1])
    return p[:4],pairs

def force(x,y,z,g):
    # z = x^2+y^2 at scale S^2, g approximates h^2/|r|^3 at scale S.
    ztail = tail(x,x,N)+tail(y,y,N)
    spread=norm(z[1:])+ztail
    zl=z[0]-spread
    require(2*spread<=z[0], 'relative distance variation')
    # Integrated residual of z g' + 3/2 z' g = 0.
    rd=z[0]*(N*(N+1)//2)+(4*N+6)*(tail(z,g,N)+ztail*norm(g))
    eg=3+up(2*rd,zl)
    ef=up(max(tail(w,g,N)+eg*norm(w) for w in (x,y)),S)
    # J solves z J = g (z I - 3 r r^T). Keep M+1 coefficients.
    zz=z[:M+1]
    zt=ztail+norm(z[M+1:])
    gt=eg+norm(g[M+1:])
    jac=[]
    ej=0
    for u,w in ((x,x),(x,y),(y,y)):
        b=[(zz[i] if u is w else 0)-3*dotcoef(u,w,i) for i in range(M+1)]
        bt=(zt if u is w else 0)+3*tail(u,w,M)
        j=[]
        for n in range(M+1):
            j.append((dotcoef(b,g,n)-sum(zz[k]*j[n-k] for k in range(1,n+1)))//zz[0])
        rem=(M+1)*zz[0]+tail(zz,j,M)+zt*norm(j)
        rem+=tail(b,g[:M+1],M)+bt*norm(g[:M+1])+gt*(norm(b)+bt)
        ej=max(ej,up(rem,zl))
        jac.append(j)
    return isqrt(zl),ef,jac,ej

def variational(J):
    # K=h^2 (acceleration derivative), W''=K W, W(0)=[I,0], W'(0)=[0,I].
    K=[]
    for n in range(M+1):
        a,b,c=[[w[n] for w in j] for j in J]
        mat=[]
        for l,m,r in ROWS:
            for i in (0,1):
                mat.append([l*a[k]+r*c[k] for k in (i,i+1)]+[m*b[k]-r*c[k] for k in (i,i+1)])
        K.append(mat)
    W=[[[int(j==i+shift)*S for j in range(8)] for i in range(4)] for shift in (0,4)]
    for n in range(M+1):
        acc=[[0]*8 for _ in range(4)]
        for k in range(n+1):
            A,B,C,E=W[n-k]
            for i,(a,b,c,d) in enumerate(K[k]):
                row=acc[i]
                for j in range(8):
                    row[j]+=a*A[j]+b*B[j]+c*C[j]+d*E[j]
        denom=S*(n+1)*(n+2)
        W.append([[x//denom for x in row] for row in acc])
    kn=[max(map(norm,A)) for A in K]
    wn=[max(map(norm,B)) for B in W]
    ew=8*((M+1)*(M+2)*(M+3)//3)+up(tail(kn,wn,M),S)
    V=[[sum(w) for w in zip(*(B[i] for B in W))] for i in range(4)]
    V+=[[sum(k*x for k,x in enumerate(w)) for w in zip(*(B[i] for B in W))] for i in range(4)]
    return V,ew,sum(wn)

def step_bound(pairs,H):
    d,e,J,ej=zip(*(force(*data) for data in pairs))
    r=min(d)
    require(256*H**2*S**3 <= D**2*r**3, 'step too long')
    ep=(N+1)*(N+2)*(N+3)//3+16*max(e)
    V,ew,w=variational(J)
    ew+=up(64*max(ej)*w,S)
    return d,ep,V,ew

def scale_error(blocks):
    return [sum(norm(A[i]) for A in blocks) for i in range(8)]

def propagate(blocks,V,H,noise):
    # V acts on (delta q, h delta v). Physical coordinates retained in blocks.
    C=[[x*(D if j<4 else H) for j,x in enumerate(row)] for row in V]
    for k,B in enumerate(blocks):
        cols=list(zip(*B))
        blocks[k]=[[sum(x*y for x,y in zip(row,col))//(S*(D if i<4 else H))
                     for col in cols] for i,row in enumerate(C)]
    rad=[8*len(blocks)+(noise if i<4 else up(noise*D,H)+1) for i in range(8)]
    return rad

def integrate(end=70, observer=None):
    q=[0,4*S,-3*S,0]
    v=[0]*4
    blocks=[]
    t=i=0
    lower=[10*S]*3
    while t<end*D:
        a,b,c,d=q
        dist=isqrt(min(a*a+b*b,c*c+d*d,(a-c)**2+(b-d)**2))
        H=min(isqrt(dist**3*D**2//(DIV**2*S**3)),end*D-t)
        require(H>0,'zero step')
        p,pairs=polynomial(q,v,H)
        ds,ep,V,ew=step_bound(pairs,H)
        r=min(ds)
        rad=scale_error(blocks)
        delta=max(rad[:4])+up(H*max(rad[4:]),D)+1
        tube=2*(delta+ep)
        require(12*tube<=r, ('error tube',i,t,r,tube))
        lower=[min(old,d-3*tube) for old,d in zip(lower,ds)]
        nonlin=up(6000*H**2*tube**2*S**3,D**2*r**4)
        noise=2*(ep+nonlin+up(ew*delta,S))
        if observer:
            observer(i,t,H,q,v,rad,ds,tube,ep,ew,p,pairs)
        # Initial truncation of h v in p[1] at most 1 unit. Translate via V.
        noise+=max(norm(row[4:]) for row in V)//S+1
        new=propagate(blocks,V,H,noise)
        q=list(map(sum,p))
        v=[sum(k*x for k,x in enumerate(w))*D//H for w in p]
        t+=H
        i+=1
        n=i
        while not n&1:
            new=[x+norm(row) for x,row in zip(new,blocks.pop())]
            n//=2
        blocks.append([[x*int(j==k) for j in range(8)] for k,x in enumerate(new)])
    return i,t,q,v,scale_error(blocks),lower

def mul(a,b):
    ab=[x*y for x in a for y in b]
    return (min(ab),max(ab))

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def sub(a,b):
    return a[0]-b[1],a[1]-b[0]

def dot(x,y):
    return add(mul(x[0],y[0]),mul(x[1],y[1]))

def jacobi(x,err):
    a,b,c,d=[(Q(z-e,S),Q(z+e,S)) for z,e in zip(x,err)]
    k=(Q(4,9),)*2
    return (sub(a,mul(c,k)),sub(b,mul(d,k))),(c,d)

U=1<<144
NAMES=('3-5','4-5','3-4')
def iv(poly,a,b,pad):
    # interval Horner on [a/U,b/U] with integer outward rounding
    x=y=0
    for v in reversed(poly):
        x,y=v+x*(b if x<0 else a)//U,v+up(y*(a if y<0 else b),U)
    return x-pad,y+pad

def deriv(p):
    return [n*e for n,e in enumerate(p) if n]

def sign(ab):
    return int(ab[0]>0)-int(ab[1]<0)

def dec(x,upper=False,digits=30):
    x=Q(x)
    w=10**digits
    n=up(x.numerator*w,x.denominator) if upper else x.numerator*w//x.denominator
    return ('-' if n<0 else '')+str(abs(n)//w)+'.'+str(abs(n)%w).zfill(digits)

def box(lo,hi):
    return [dec(lo),dec(hi,True)]

def classify(x,y,tube,t,H,k,records):
    # Errors for a pair in position, u-velocity and u-acceleration.
    X=(x,y)
    V=tuple(map(deriv,X))
    A=tuple(map(deriv,V))
    def pos(a,b):
        return tuple(iv(w,a,b,2*tube) for w in X)
    def vel(a,b):
        return tuple(iv(w,a,b,4*tube) for w in V)
    def at(a):
        return sign(dot(pos(a,a),vel(a,a)))
    todo=[(0,U)]
    while todo:
        a,b=todo.pop()
        P=pos(a,b)
        B=vel(a,b)
        if sign(dot(P,B)):
            continue
        acc=tuple(iv(w,a,b,4*tube) for w in A)
        direction=sign(add(dot(B,B),dot(P,acc)))
        if direction:
            if t==0 and a==0:
                require(direction==-1,'initial rest')
                continue
            l,h=at(a),at(b)
            require(l*h!=0,('boundary sign',k,t,a,b))
            if l==h:
                continue
            require(h==direction,'orientation')
            # On a strictly monotone segment there is exactly one zero.
            while b-a>1<<30:
                m=(a+b)//2
                side=at(m)
                if not side:
                    n=(b-a)//8
                    if not (n and at(m-n)==l and at(m+n)==h):
                        # The parent bracket is still certified. Keep it if
                        # the uncertainty in g makes further bisection unsafe.
                        break
                    a,b=m-n,m+n
                elif side==l:
                    a=m
                else:
                    b=m
            P=pos(a,b)
            d0,d1=dot(P,P)
            require(d0>0,'distance enclosure')
            require((b-a)*H*10**24<D*U and (isqrt(d1)+1-isqrt(d0))*10**24<S,
                    ('insufficient isolation',k,t,a,b))
            records.append([NAMES[k],'min' if h>0 else 'max',
                  *box(Q(t*U+a*H,D*U),Q(t*U+b*H,D*U)),
                  *box(Q(isqrt(d0),S),Q(isqrt(d1)+1,S))])
        else:
            m=(a+b)//2
            require(a<m<b, 'subdivision exhausted')
            todo.extend([(m,b),(a,m)])

# Pairwise turning points at and beyond t = 70. J is a positive quarter-turn.
def times(a,X):
    return tuple(mul(a,b) for b in X)

def J(X):
    return ((-X[1][1],-X[1][0]),X[0])

def unit(X):
    p,q=dot(X,X)
    require(p>0,'unit direction')
    A=10**45
    l=isqrt(p.numerator*A*A//p.denominator)
    h=isqrt(q.numerator*A*A//q.denominator)+1
    return times((Q(A,h),Q(A,l)),X)

def band(a,x,b,where):
    require(Q(a)<x[0]<=x[1]<Q(b),where)

def tail_constants():
    # All input decimals are exact. See README for the meanings of the bounds.
    b,v,a,mu = Q('1.2'),Q('1.9'),Q(28),Q(5,9)
    d=a-mu*b
    torque=3*b*b/(v*d*d)
    require(torque<Q('.004') and Q('.334')-torque>Q('.33')
            and Q('.335')+torque<Q('.34'),'angular momentum')
    V,L,m=Q('2.6'),Q('.34'),Q('.33')
    require(Q('2.36')+12/(v*d)<V,'velocity')
    w=Q('4.65')
    require(w*w>18*b,'scaled speed')
    change_e=(L+w)*b/(3*v*d*d)
    change_N=L/(v*a)
    require(change_e<Q('.002') and change_e+change_N<Q('.011'),'direction')
    rem=mu*(b*V+mu*w)/a
    require(rem<Q('.12'),'radial correction')
    require(v-4*Q('.028')/m-rem > Q('1.4')*(1+mu*b/a),'d35')
    require(V-5*(Q('.972')-Q('.78'))/L+rem<0,'negative sector')
    require(v-5*(Q('.995')-Q('.89'))/m-rem>0,'positive sector')
    require(V-5*Q('1.972')/L+rem < -25*(1+mu*b/a),'inward burst')
    require(v+5*Q('.005')/L-rem > Q('1.8')*(1+mu*b/a),'outward burst')
    acc=6*b/d**3
    err=5*mu*b/a+(b*V+mu*w)**2/a+b*b*(1+mu*b/a)*(12/d**2+mu*acc)
    require(err<Q('1.5') and 25*(1-Q('.89')**2)>err**2,'simple outer roots')
    require(9*Q('.98')/b**2>acc,'simple inner roots')

def terminal(result):
    i,t,q,w,errors,lower=result
    require(t==70*D and min(lower)>0,'finite segment')
    X,x=jacobi(q,errors[:4])
    V,W=jacobi(w,errors[4:])
    N0,u0=unit(X),unit(x)
    L=dot(J(x),W)
    lam=(-L[1],-L[0])
    e=tuple(sub(a,b) for a,b in zip(times((lam[0]/9,lam[1]/9),J(W)),u0))
    band('.334',lam,'.335','clockwise angular momentum')
    band(Q('.988')**2,dot(e,e),Q('.990')**2,'eccentricity')
    band('-.984',dot(N0,J(e)),'-.983','projection')
    require(dot(N0,J(u0))[0]>Q('.99') and dot(x,W)[1]<0,'phase')
    require(dot(x,x)[1]<Q('1.2')**2 and dot(X,X)[0]>28**2,'separation')
    require(dot(N0,V)[0]>Q('2.34') and dot(V,V)[1]<Q('2.36')**2,'outer speed')
    require(Q('2.34')**2-24/(28-Q(2,3))>Q('1.9')**2,'radial bootstrap')
    require(Q(769,60)+Q(9,8)*Q('1.9')**2>20/Q('1.2'),'energy bootstrap')
    tail_constants()
    return dict(steps=i,R2=dot(X,X),Rdot=dot(N0,V),V2=dot(V,V),lambda_abs=lam,
                e2=dot(e,e),k=dot(N0,J(e)),y=dot(N0,J(u0)),radial=dot(x,W))

def certify():
    records=[]
    def inspect(i,t,h,q,v,rad,ds,B,ep,ew,p,pairs):
        for k,(x,y,z,g) in enumerate(pairs):
            classify(x,y,B,t,h,k,records)
    result=integrate(70,inspect)
    evidence=terminal(result)
    records.sort(key=lambda z:Q(z[2]))
    prev=Q(0)
    for row in records:
        lo,hi,dl,dh=map(Q,row[2:])
        require(prev<lo<hi<70 and 0<dl<dh,'order')
        prev=hi
    for pair,num in zip(NAMES,(20,32,39)):
        kinds=[z[1] for z in records if z[0]==pair]
        expected=['min','max']*(num-1)+['min']+(['max'] if pair=='4-5' else [])
        require(kinds==expected,('finite count',pair,len(kinds)))
    last=max(i for i,r in enumerate(records) if r[0]=='3-5')
    require(last==129 and Q('59.40406511231002392471')<Q(records[last][2])
            and Q(records[last][3])<Q('59.40406511231002392472'),'last d35 turn')
    word=[('3-4','min'),('4-5','max'),('3-4','max'),('4-5','min')]
    require(len(records)==180 and all(tuple(z[:2])==word[i%4]
            for i,z in enumerate(records[last+1:])),'finite itinerary')
    if '--events' in sys.argv:
        print(json.dumps({'events':records,'terminal':evidence},default=str))
    print(json.dumps({'interval':['1','1']}))

if __name__=='__main__':
    certify()
