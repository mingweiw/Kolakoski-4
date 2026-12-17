const D=9, M=13, n=1<<M
// The first depth with a forced visible pair, or D+1 if none.
function cutoff(t,d){
  let r=0
  for(let f of [0,1]){
    let u=D+1
    for(let j=0;j+1<t.length;j++){
      if(!f) u=Math.min(u,Math.max(d[j],d[j+1]))
      f=+(!f || t[j]==1)
    }
    r=Math.max(r,u)
  }
  return r
}
// Input t as a bit mask, first symbol in the least significant bit.
function special(m,l){
  let w=[],t=[],d=Array(l).fill(D+1)
  for(let i=0;i<l;i++){
    let a=1+(m>>i&1), c=w.length%2?3-a:a, y=[]
    t.push(a)
    for(let [b,j] of w){
      for(let u=0;u<b;u++) y.push([c,j])
      c=3-c
    }
    y.push([a,i])
    for(let [b,j] of y) if(b==2) d[j]=Math.min(d[j],i+1)
    w=y
  }
  return cutoff(t,d)>l
}
const S=Array.from({length:D+1},(_,l)=>
  Array.from({length:1<<l},(_,m)=>special(m,l)))
function collars(){
  let h=new Map()
  for(let m=0;m<512;m++) for(let a of [1,2]){
    let p=Array.from({length:9},(_,i)=>1+(m>>i&1))
    if(/111|222|12121|21212|11221122|22112211/.test(p.join('')))continue
    let b=[],v=[]
    for(let i=0;i<9;i++){
      let c=i%2?3-a:a
      b.push(c); v.push(p[i]==1?0:1)
      if(p[i]==2){ b.push(c); v.push(-1) }
    }
    for(let j=3;j+3<b.length;j++){
      let u=b.slice(j-3,j+4),t=v.slice(j-3,j+4)
      h.set(u.join('')+t.join(''),{a:u,t,p:3,q:4})
    }
  }
  return [...h.values()]
}
function overlap(){
  let count=0,peak=0
  function descend(rows){
    let r=rows.at(-1),{a,p,q}=r
    if(rows.length<=D){
      for(let first of [1,2]){
        let b=[],t=[],f=[],c=first
        for(let h of a){
          f.push(b.length)
          b.push(c); t.push(h==1?0:1)
          if(h==2){ b.push(c); t.push(-1) }
          c=3-c
        }
        f.push(b.length); r.f=f
        rows.push({a:b,t,p:f[p],q:f[q]})
        descend(rows); rows.pop()
      }
      return
    }
    let score=new Float64Array(q-p)
    for(let l=0;l<=D;l++){
      let row=rows[D-l], inc=Math.min(1.5**l,7)
      for(let x=row.p-3;x<row.q+3;x++){
        let e=row.t[x]
        if(!e || x<row.p&&e<0 || x>=row.q&&e>0)continue
        let z=x+e,m=0,C=[]
        for(let i=0;i<l;i++){
          let u=rows[D-l+i],f=u.f
          C=C.filter(y=>u.a[y]==1).map(y=>f[y])
          let y=e>0?f[z]:f[z+1]-1
          C.push(y); z=y+e
          m+=(rows[D-l+i+1].a[y]-1)<<i
        }
        if(l && !S[l-1][m%(1<<(l-1))]) continue
        for(let w of C) if(w>=p && w<q && a[w]==2) score[w-p]+=inc
        if(!S[l][m]) continue
        for(let i=0;i<3;i++){
          let w=z+i*e
          if(w<p||w>=q||a[w]!=2)continue
          let need=i==0?1:i==1?1+a[z]:2*a[z]+a[z+e]
          if(i==2 && need==6) continue
          if(need<=D-l) score[w-p]+=inc
        }
      }
    }
    for(let k=p;k<q;k++) if(a[k]==2){
      count++; peak=Math.max(peak,score[k-p])
    }
  }
  for(let r of collars()) descend([r])
  return [count,peak]
}
// U[k][seed*2^k + p] advances the k color bits across seed+1.
const U=Array.from({length:M+1},(_,k)=>new Uint32Array(2<<k))
for(let k=1;k<=M;k++){
  let m=1<<k
  for(let p=0;p<m;p++){
    let c=(p&1)*(m/2),b=U[k-1][(p>>1)+c]
    U[k][p]=2*b+1-(p&1)
    U[k][p+m]=2*U[k-1][b+c]+1-(p&1)
  }
}
// 10^8 times the upper and lower bounds for v.
const hi=new Int32Array(2*n)
const lo=Array.from({length:M+1},(_,k)=>new Int32Array(1<<k).fill(1e9))
function lengths(){
  let L=Uint32Array.of(1,2),A=Uint32Array.of(1,0)
  for(let j=1;j<21;j++){
    let G=new Uint32Array(2*L.length),R=new Uint32Array(G.length)
    for(let i=0;i<L.length;i++){
      let u=A[i]^1
      G[2*i]=L[i]; G[2*i+1]=L[i]+L[u]
      R[2*i]=2*A[i]+1; R[2*i+1]=2*A[u]
    }
    L=G; A=R
  }
  let mn=1e9,mx=0
  for(let i=0;i<L.length;i++){
    let p=(i>>1)%n,z=(i&1)*n+p
    hi[z]=Math.max(hi[z],21476*L[i]+973000)
    if(!(i&1))continue
    mn=Math.min(mn,L[i]); mx=Math.max(mx,L[i])
    for(let k=0;k<=M;k++){
      let r=p%(1<<k)
      lo[k][r]=Math.min(lo[k][r],18359*L[i]-839000)
    }
  }
  return [mn,mx,lo[1][1]]
}
const weight=(i,x)=>Math.min(x,Math.floor(7*x/1.5**Math.max(i,0)))
function penalty(p){
  let w=[],t=[],d=Array(D).fill(D+1),v=[]
  for(let i=0;i<D;i++){
    let k=M-i-1,c=1+(p>>i&1),r=p>>(i+1),y=[]
    function append(j){
      y.push([c,j])
      if(c==2 && d[j]>D){
        d[j]=i+1
        v[j]=Math.min(weight(i+1,lo[k][r]),weight(i-1,44900000))
      }
      r=U[k][r+((c-1)<<k)]
    }
    for(let [a,j] of w){
      for(let u=0;u<a;u++)append(j)
      c=3-c
    }
    t.push(c); append(i); w=y
  }
  let r=cutoff(t,d)
  if(r>D)return 0
  let result=1e9
  for(let f of [0,1]){
    let h=0
    for(let i=0;i<D-1;i++){
      if(!f && Math.max(d[i],d[i+1])<=r) h=Math.max(h,Math.min(v[i],v[i+1]))
      f=+(!f || t[i]==1)
    }
    result=Math.min(result,h)
  }
  return result
}
const unit=10n**13n
const ceil=(x,y)=>(x+y-1n)/y
function expUp(p,q){
  let m=32768n*BigInt(q)
  let a=ceil(unit*m,m-BigInt(p))
  for(let i=0;i<15;i++)a=ceil(a*a,unit)
  return a
}
function root5(x){
  let a=0n,b=4n*unit,y=x*unit**4n
  if(b**5n<y)throw Error("large root")
  while(b-a>1n){
    let m=(a+b)>>1n
    if(m**5n>=y)b=m
    else a=m
  }
  return b
}
function pressure(){
  let h=Array.from({length:n},(_,p)=>penalty(p))
  let weights=[],next=[],g=expUp(12,100)
  for(let z=0;z<2*n;z++){
    let p=z%n,b=Math.max(130000000,hi[z])
    let term=x=>expUp(12*b-1100*h[x],100*b)
    let a=unit+term(n-1-p)+term(U[M][z])
    let r=z>=n?0:!p?14:32-Math.clz32(p&-p)
    let u=20-r, d=3**u, m=Math.min(6*d,100*2**u)
    let w=expUp(53*m-(z>=n?120*d:0),5000*d)
    weights.push(ceil(root5(a>g?a:g)*w,unit))
    let c=(p&1)*n,x=p>>1,y=U[M-1][x+c/2]
    next.push(z<n?[x+c]:[x+c,y+c])
  }
  let v=weights.map(()=>unit)
  for(let j=1;j<=100;j++){
    let u=weights.map((w,z)=>{
      let s=0n
      for(let i of next[z])s+=v[i]>v[i+n/2]?v[i]:v[i+n/2]
      return ceil(s*w,unit)
    })
    if(j==100)return Math.max(...u.map((x,i)=>Number(ceil(1000000n*x,v[i]))))
    v=u
  }
}
console.log(collars().length,S.map(x=>x.filter(Boolean).length),overlap())
console.log(lengths(),pressure())
