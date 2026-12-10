import os
# pi(n), n<=1e9. Small n: odd sieve. Large n: shifted Lehmer, phi by
# tail stack with hard leaves + mod-2310 wheel inclusion at s=9; pi
# queries via runtime pi table and adler32 sweeps of a coprime-to-6
# sieve seeded by an incremental mod-510510 wheel. Tables runtime-built.
def sieve6(limit,mp):
 size=(limit//6)*2+(limit%6>=1)+(limit%6>=5)
 pat=bytearray(b"\x01"*10010);per=10010
 for p in (5,7,11,13):
  t2=p+4 if p%6==1 else p+2
  for t in (p,t2):
   v=p*t;st=(v//6)*2+(v%6==5)
   pat[st::2*p]=bytes((10009-st)//(2*p)+1)
  pat[(p//6)*2+(p%6==5)]=0
 if size>300000:
  pat*=17;per=170170
  for t in (17,19):
   v=17*t;st=(v//6)*2+(v%6==5)
   pat[st::34]=bytes((170169-st)//34+1)
  pat[(17//6)*2+(17%6==5)]=0
 s=pat*((size+per-1)//per);del s[size:];s[0]=0
 for p in (5,7,11,13,17):
  if p<=limit:s[(p//6)*2+(p%6==5)]=1
 zeros=memoryview(bytes(size//34+2))
 for p in mp:
  if p*p>limit:break
  if p<19 and per>10010:continue
  step=2*p;t2=p+4 if p%6==1 else p+2
  for t in (p,t2):
   v=p*t;st=(v//6)*2+(v%6==5)
   if st<size:s[st::step]=zeros[:(size-1-st)//step+1]
 return s
def direct(n):
 if n<2:return 0
 s=bytearray(b"\x01"*((n+1)//2));s[0]=0
 for p in range(3,int(n**.5)+1,2):
  if s[p//2]:s[p*p//2::p]=bytes(((n+1)//2-1-p*p//2)//p+1)
 return 1+s.count(1)
def lehmer(n):
 from zlib import adler32
 from itertools import accumulate,compress
 root=int(n**.5);ss_lim=root+200
 ss=bytearray(b"\x01"*((ss_lim+1)//2));ss[0]=0
 for p in range(3,int(ss_lim**.5)+1,2):
  if ss[p//2]:
   st=p*p//2;ss[st::p]=bytes(((ss_lim+1)//2-1-st)//p+1)
 pr=[2]+list(compress(range(3,root+1,2),ss[1:]))
 a0=0
 while pr[a0]**4<=n:a0+=1
 A=a0+3;Y=n//pr[A];sieve=sieve6(Y,pr[6:]);b=len(pr)
 T=int(Y**(2/3))+10;t3=n//(pr[A]*pr[A])+10
 if t3>T:T=t3
 buf=bytearray(T+1);buf[1:T+1:2]=ss[:(T+1)//2];buf[2]=1
 tb=list(accumulate(buf))
 pat=bytearray(b"\x01"*2310)
 for p in (2,3,5,7,11):pat[0::p]=bytes((2309)//p+1)
 pat[0]=0;wp=list(accumulate(pat))
 keys=[];get=tb.__getitem__;sp=0;ct=(A+b-1)*(b-A)//2+A-1
 cb=[p*p*p for p in pr[:A+1]]
 stack=[(n,A,1)];pop=stack.pop;push=stack.append;kapp=keys.append
 while stack:
  x,s,sign=pop()
  while 1:
   if x<2:break
   if x<pr[s]:ct+=sign;break
   if x<=Y and cb[s]>x:
    ct+=sign*(1-s);m=tb[int(x**.5)];v=0
    if x<=T:v=tb[x]
    else:kapp((x<<1)|(sign>0))
    if m>s:v+=sum(map(get,map(x.__floordiv__,pr[s:m])))-(s+m-1)*(m-s)//2
    sp+=sign*v;break
   if s==9:
    f=x//2310*480+wp[x%2310]
    y=x//13;f-=y//2310*480+wp[y%2310]
    y=x//17;f-=y//2310*480+wp[y%2310]
    y=x//221;f+=y//2310*480+wp[y%2310]
    y=x//19;f-=y//2310*480+wp[y%2310]
    y=x//247;f+=y//2310*480+wp[y%2310]
    y=x//323;f+=y//2310*480+wp[y%2310]
    y=x//4199;f-=y//2310*480+wp[y%2310]
    y=x//23;f-=y//2310*480+wp[y%2310]
    y=x//299;f+=y//2310*480+wp[y%2310]
    y=x//391;f+=y//2310*480+wp[y%2310]
    y=x//437;f+=y//2310*480+wp[y%2310]
    y=x//5083;f-=y//2310*480+wp[y%2310]
    y=x//5681;f-=y//2310*480+wp[y%2310]
    y=x//7429;f-=y//2310*480+wp[y%2310]
    y=x//96577;f+=y//2310*480+wp[y%2310]
    ct+=sign*f;break
   push((x//pr[s-1],s-1,-sign));s-=1
 c=A
 while pr[c]**3<=n:c+=1
 for i in range(A,c):
  q=n//pr[i];m=tb[int(q**.5)]
  if m>i:sp-=sum(map(get,map(q.__floordiv__,pr[i:m])))-(i+m-1)*(m-i)//2
 mv=memoryview(sieve);ad=adler32;sw=0;keys.sort();cum=2;prev=0
 for key in keys:
  q=key>>1;r=(q+2)//3-(q%6==4)
  if r>prev:cum+=(ad(mv[prev:r])&65535)-1;prev=r
  sw+=cum if key&1 else -cum
 cum=2;prev=0
 for q in map(n.__floordiv__,reversed(pr[A:])):
  r=(q+2)//3-(q%6==4);d=r-prev
  if d>32:cum+=(ad(mv[prev:r])&65535)-1;prev=r
  elif d:cum+=sieve.count(1,prev,r);prev=r
  sw-=cum
 return ct+sw+sp
def main():
 d=os.environ.get("MAKEFUN_INPUT_DIR","/input")
 try:name=os.listdir(d)[0]
 except OSError:
  data=os.read(0,64);n=int(data) if data.strip() else 0
  ans=direct(n) if n<350000 else lehmer(n)
  os.write(1,str(ans).encode()+b"\n");os._exit(0)
 fd=os.open(d+"/"+name,os.O_RDONLY);n=int(os.read(fd,64))
 ans=direct(n) if n<350000 else lehmer(n)
 o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 fd=os.open(o+"/"+name[:-3]+".out",os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644)
 os.write(fd,str(ans).encode()+b"\n");os._exit(0)
if __name__=="__main__":main()
