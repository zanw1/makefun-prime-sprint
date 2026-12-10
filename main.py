import os
# pi(n), n<=1e9: shifted Lehmer, hard leaves, runtime-built tables only.
def mark(s,p,lim,z):
 for t in (p,p+4 if p%6==1 else p+2):
  v=p*t;st=(v-1)//3
  if st<lim:s[st::2*p]=z[:(lim-1-st)//(2*p)+1]
def lehmer(n):
 if n<120000:
  m=(n+1)//2 or 1;s=bytearray(b"\x01"*m);s[0]=0
  for p in range(3,int(n**.5)+1,2):
   if s[p//2]:
    st=p*p//2;s[st::p]=bytes((m-1-st)//p+1)
  return s.count(1)+(n>1)
 from zlib import adler32
 from itertools import accumulate,compress
 root=int(n**.5)
 ss=bytearray(b"\x01"*((root+1)//2));ss[0]=0
 for p in range(3,int(root**.5)+1,2):
  if ss[p//2]:
   st=p*p//2;ss[st::p]=bytes(((root+1)//2-1-st)//p+1)
 pr=[2]+list(compress(range(3,root+1,2),ss[1:]))
 A=ss.count(1,1,(int(root**.5)+1)//2)+3;pa=pr[A];Y=n//pa;b=len(pr);T=min(16000,root)
 buf=bytearray(T+1);buf[1:T+1:2]=ss[:(T+1)//2];buf[2]=1
 tb=list(accumulate(buf))
 size=(Y+2)//3-(Y%6==4);z=memoryview(bytes(size//34+1002))
 pat=bytearray(b"\x01"*10010)
 for p in (5,7,11,13):mark(pat,p,10010,z)
 pat[1:5]=bytes(4);start=6
 if size>300000:
  pat*=17;mark(pat,17,170170,z);pat[5]=0;start=7
 per=len(pat);sieve=pat*((size+per-1)//per);del sieve[size:];sieve[0]=0;sieve[1:6]=b"\x01"*5
 for p in pr[start:]:
  if p*p>Y:break
  mark(sieve,p,size,z)
 pat=bytearray(b"\x01"*2310)
 for p in (2,3,5,7,11):pat[0::p]=bytes(2309//p+1)
 pat[0]=0;wp=list(accumulate(pat));pos=[1];neg=[]
 for a in pr[5:9]:pos,neg=pos+[d*a for d in neg],neg+[d*a for d in pos]
 keys=[];sp=0;ct=(A+b-1)*(b-A)//2+A-1;cb=[p*p*p for p in pr[:A+1]]
 stack=[(n,A,1)]
 while stack:
  x,s,sign=stack.pop()
  while 1:
   if x<=Y and cb[s]>x:
    ct+=sign*(1-s);m=tb[int(x**.5)]
    v=tb[x] if x<=T else keys.append((x<<1)|(sign>0)) or 0
    if m>s:
     lo=s;split=tb[x//(T+1)]
     if split>lo:
      if split>m:split=m
      keys.extend([((x//p)<<1)|(sign>0) for p in pr[lo:split]]);lo=split
     v+=sum([tb[x//p] for p in pr[lo:m]])-(s+m-1)*(m-s)//2
    sp+=sign*v;break
   if s==9:
    f=0
    for d in pos:y=x//d;f+=y//2310*480+wp[y%2310]
    for d in neg:y=x//d;f-=y//2310*480+wp[y%2310]
    ct+=sign*f;break
   stack.append((x//pr[s-1],s-1,-sign));s-=1
 for i in range(A,tb[int(n**(1/3))+2]):
  q=n//pr[i];m=tb[int(q**.5)]
  if m>i:
   lo=i;split=tb[q//(T+1)]
   if split>lo:
    if split>m:split=m
    keys.extend([(q//p)<<1 for p in pr[lo:split]]);lo=split
   sp-=sum([tb[q//p] for p in pr[lo:m]])-(i+m-1)*(m-i)//2
 mv=memoryview(sieve);ad=adler32;sw=0;keys.sort();cum=2;prev=0;cnt=sieve.count
 for key in keys:
  q=key>>1;r=(q+2)//3-(q%6==4);d=r-prev
  if d>32:cum+=(ad(mv[prev:r])&65535)-1
  elif d:cum+=cnt(1,prev,r)
  prev=r;sw+=cum if key&1 else -cum
 cum=2;prev=0
 for q in map(n.__floordiv__,reversed(pr[A:])):
  r=(q+2)//3-(q%6==4);d=r-prev
  if d>32:cum+=(ad(mv[prev:r])&65535)-1
  elif d:cum+=cnt(1,prev,r)
  prev=r;sw-=cum
 return ct+sw+sp
def main():
 d=os.getenv("MAKEFUN_INPUT_DIR","/input");name=os.listdir(d)[0]
 n=int(os.read(os.open(d+"/"+name,os.O_RDONLY),64))
 fd=os.open(os.getenv("MAKEFUN_OUTPUT_DIR","/output")+"/"+name[:-3]+".out",os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644)
 os.write(fd,str(lehmer(n)).encode()+b"\n");os._exit(0)
if __name__=="__main__":main()
