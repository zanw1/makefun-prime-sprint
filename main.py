import os
# pi(n), n<=1e9: shifted Lehmer, hard leaves, runtime-built tables only.
# round18: fewer AST nodes (compile cost), slot formulas, unified main.
def mark(s,p,lim,z):
 for t in (p,p+4 if p%6==1 else p+2):
  v=p*t;st=(v-1)//3
  if st<lim:s[st::2*p]=z[:(lim-1-st)//(2*p)+1]
def sieve6(limit,mp):
 size=(limit+2)//3-(limit%6==4)
 z=memoryview(bytes(size//34+1002))
 pat=bytearray(b"\x01"*10010);per=10010
 for p in (5,7,11,13):mark(pat,p,10010,z)
 pat[1:5]=bytes(4)
 if size>300000:
  pat*=17;per=170170;mark(pat,17,per,z);pat[5]=0;mp=mp[1:]
 s=pat*((size+per-1)//per);del s[size:];s[0]=0;s[1:6]=b"\x01"*5
 for p in mp:
  if p*p>limit:break
  mark(s,p,size,z)
 return s
def direct(n):
 m=(n+1)//2 or 1;s=bytearray(b"\x01"*m);s[0]=0
 for p in range(3,int(n**.5)+1,2):
  if s[p//2]:
   st=p*p//2;s[st::p]=bytes((m-1-st)//p+1)
 return s.count(1)+(n>1)
def lehmer(n):
 from zlib import adler32
 from itertools import accumulate,compress
 root=int(n**.5)
 ss=bytearray(b"\x01"*((root+1)//2));ss[0]=0
 for p in range(3,int(root**.5)+1,2):
  if ss[p//2]:
   st=p*p//2;ss[st::p]=bytes(((root+1)//2-1-st)//p+1)
 pr=[2]+list(compress(range(3,root+1,2),ss[1:]))
 a0=0
 while pr[a0]*pr[a0]<=root:a0+=1
 A=a0+3;pa=pr[A];Y=n//pa;sieve=sieve6(Y,pr[6:]);b=len(pr)
 T=max(int(Y**(2/3)),n//pa**2)+10
 buf=bytearray(T+1);buf[1:T+1:2]=ss[:(T+1)//2];buf[2]=1
 tb=list(accumulate(buf))
 pat=bytearray(b"\x01"*2310)
 for p in (2,3,5,7,11):pat[0::p]=bytes(2309//p+1)
 pat[0]=0;wp=list(accumulate(pat))
 DS=[(1,1)]
 for a in (13,17,19,23):DS+=[(d*a,-sg) for d,sg in DS]
 keys=[];get=tb.__getitem__;sp=0;ct=(A+b-1)*(b-A)//2+A-1
 cb=[p*p*p for p in pr[:A+1]]
 stack=[(n,A,1)];pop=stack.pop;push=stack.append;kapp=keys.append
 while stack:
  x,s,sign=pop()
  while 1:
   if x<=Y and cb[s]>x:
    ct+=sign*(1-s);m=tb[int(x**.5)];v=0
    if x<=T:v=tb[x]
    else:kapp((x<<1)|(sign>0))
    if m>s:v+=sum(map(get,map(x.__floordiv__,pr[s:m])))-(s+m-1)*(m-s)//2
    sp+=sign*v;break
   if s==9:
    f=0
    for d,sg in DS:
     y=x//d;f+=sg*(y//2310*480+wp[y%2310])
    ct+=sign*f;break
   push((x//pr[s-1],s-1,-sign));s-=1
 for i in range(A,tb[int(n**(1/3))+2]):
  q=n//pr[i];m=tb[int(q**.5)]
  if m>i:sp-=sum(map(get,map(q.__floordiv__,pr[i:m])))-(i+m-1)*(m-i)//2
 mv=memoryview(sieve);ad=adler32;sw=0;keys.sort();cum=2;prev=0
 for key in keys:
  q=key>>1;r=(q+2)//3-(q%6==4);d=r-prev
  if d>16:cum+=(ad(mv[prev:r])&65535)-1;prev=r
  elif d:cum+=sieve.count(1,prev,r);prev=r
  sw+=cum if key&1 else -cum
 cum=2;prev=0
 for q in map(n.__floordiv__,reversed(pr[A:])):
  r=(q+2)//3-(q%6==4);d=r-prev
  if d>32:cum+=(ad(mv[prev:r])&65535)-1;prev=r
  elif d:cum+=sieve.count(1,prev,r);prev=r
  sw-=cum
 return ct+sw+sp
def main():
 d=os.getenv("MAKEFUN_INPUT_DIR","/input")
 try:
  name=os.listdir(d)[0]
  n=int(os.read(os.open(d+"/"+name,os.O_RDONLY),64))
  fd=os.open(os.getenv("MAKEFUN_OUTPUT_DIR","/output")+"/"+name[:-3]+".out",os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644)
 except (OSError,IndexError):
  n=int(os.read(0,64) or 0);fd=1
 os.write(fd,str(direct(n) if n<120000 else lehmer(n)).encode()+b"\n");os._exit(0)
if __name__=="__main__":main()
