import os
# pi(n), n<=1e9. Small n: odd sieve. Large n: shifted Lehmer, phi by
# stack with hard leaves + mod-2310 wheel inclusion for s<=9; pi
# queries via runtime pi table and adler32 sweeps of a coprime-to-6
# sieve seeded by a mod-30030 wheel. All tables runtime-built.
def sieve6(limit,mp):
 size=(limit//6)*2+(limit%6>=1)+(limit%6>=5)
 pat=bytearray(b"\x01"*10010)
 for p in (5,7,11,13):
  t2=p+4 if p%6==1 else p+2
  for t in (p,t2):
   m=p*t;st=(m//6)*2+(m%6==5)
   pat[st::2*p]=bytes((10009-st)//(2*p)+1)
  pat[(p//6)*2+(p%6==5)]=0
 s=pat*((size+10009)//10010);del s[size:];s[0]=0
 for p in (5,7,11,13):
  if p<=limit:s[(p//6)*2+(p%6==5)]=1
 zeros=memoryview(bytes(size//34+2))
 root=int(limit**0.5)
 while (root+1)*(root+1)<=limit:root+=1
 while root*root>limit:root-=1
 for p in mp:
  if p>root:break
  step=2*p;t2=p+4 if p%6==1 else p+2
  for t in (p,t2):
   m=p*t;st=(m//6)*2+(m%6==5)
   if st<size:s[st::step]=zeros[:(size-1-st)//step+1]
 return s
def direct(n):
 if n<2:return 0
 size=(n+1)//2
 pat=bytearray(b"\x01"*15015)
 for p in (3,5,7,11,13):
  st=(p-1)//2;pat[st::p]=bytes((15015-1-st)//p+1)
 s=pat*((size+15014)//15015);del s[size:];s[0]=0
 for p in (3,5,7,11,13):
  if p<=n:s[p//2]=1
 zeros=memoryview(bytes(size//17+2))
 root=int(n**0.5)
 while (root+1)*(root+1)<=n:root+=1
 while root*root>n:root-=1
 for p in range(17,root+1,2):
  if s[p//2]:
   st=p*p//2;s[st::p]=zeros[:(size-1-st)//p+1]
 if n<500000:return 1+s.count(1)
 from zlib import adler32
 total=1;mv=memoryview(s)
 for a in range(0,len(s),65519):
  total+=(adler32(mv[a:a+65519])&0xFFFF)-1
 return total
def lehmer(n):
 from zlib import adler32
 from itertools import accumulate,compress
 from math import isqrt
 root=isqrt(n);ss_lim=root+200
 ss=bytearray(b"\x01"*((ss_lim+1)//2));ss[0]=0
 for p in range(3,isqrt(ss_lim)+1,2):
  if ss[p//2]:
   st=p*p//2;ss[st::p]=bytes(((ss_lim+1)//2-1-st)//p+1)
 pr=[2]+list(compress(range(3,root+1,2),ss[1:]))
 a0=0
 while pr[a0]**4<=n:a0+=1
 A=a0+3;Y=n//pr[A];sieve=sieve6(Y,pr[6:]);b=len(pr)
 T=int(Y**(2/3))+100;t3=n//(pr[A]*pr[A])+10
 if t3>T:T=t3
 buf=bytearray(T+1);buf[1:T+1:2]=ss[:(T+1)//2];buf[2]=1
 tb=list(accumulate(buf))
 pat=bytearray(b"\x01"*2310)
 for p in (2,3,5,7,11):pat[0::p]=bytes((2310-1)//p+1)
 pat[0]=0;wp=list(accumulate(pat))
 lp=[];ln=[];get=tb.__getitem__;sp=0;ix=0;ct=0
 cb=[p*p*p for p in pr[:A+1]]
 stack=[(n,A,1)];pop=stack.pop;push=stack.append
 while stack:
  x,s,sign=pop()
  if x<2:continue
  if s<=5:
   ct+=sign*((x//2310)*480+wp[x%2310]);continue
  if x<pr[s]:
   ct+=sign;continue
  if x<=Y and cb[s]>x:
   ct+=sign*(1-s);m=tb[isqrt(x)]
   if sign>0:
    if x<=T:sp+=tb[x]
    else:lp.append(x)
    if m>s:
     sp+=sum(map(get,map(x.__floordiv__,pr[s:m])))
     ix+=(s+m-1)*(m-s)//2
   else:
    if x<=T:sp-=tb[x]
    else:ln.append(x)
    if m>s:
     sp-=sum(map(get,map(x.__floordiv__,pr[s:m])))
     ix-=(s+m-1)*(m-s)//2
   continue
  if s<=9:
   f=(x//2310)*480+wp[x%2310]
   y=x//13;f-=(y//2310)*480+wp[y%2310]
   if s>=7:
    y=x//17;f-=(y//2310)*480+wp[y%2310]
    y=x//221;f+=(y//2310)*480+wp[y%2310]
    if s>=8:
     y=x//19;f-=(y//2310)*480+wp[y%2310]
     y=x//247;f+=(y//2310)*480+wp[y%2310]
     y=x//323;f+=(y//2310)*480+wp[y%2310]
     y=x//4199;f-=(y//2310)*480+wp[y%2310]
     if s==9:
      y=x//23;f-=(y//2310)*480+wp[y%2310]
      y=x//299;f+=(y//2310)*480+wp[y%2310]
      y=x//391;f+=(y//2310)*480+wp[y%2310]
      y=x//437;f+=(y//2310)*480+wp[y%2310]
      y=x//5083;f-=(y//2310)*480+wp[y%2310]
      y=x//5681;f-=(y//2310)*480+wp[y%2310]
      y=x//7429;f-=(y//2310)*480+wp[y%2310]
      y=x//96577;f+=(y//2310)*480+wp[y%2310]
   ct+=sign*f;continue
  push((x,s-1,sign));push((x//pr[s-1],s-1,-sign))
 c=A
 while pr[c]**3<=n:c+=1
 s3=0
 for i in range(A,c):
  q=n//pr[i];m=tb[isqrt(q)]
  if m>i:
   sp-=sum(map(get,map(q.__floordiv__,pr[i:m])))
   s3+=(i+m-1)*(m-i)//2
 mv=memoryview(sieve);ad=adler32;sw=0
 keys=[(x<<1)|1 for x in lp]+[x<<1 for x in ln];keys.sort()
 cum=2;prev=0
 for key in keys:
  q=key>>1;r=(q+2)//3-(q%6==4)
  if r>prev:
   cum+=(ad(mv[prev:r])&0xFFFF)-1;prev=r
  sw+=cum if key&1 else -cum
 cum=2;prev=0
 for q in map(n.__floordiv__,reversed(pr[A:])):
  r=(q+2)//3-(q%6==4)
  cum+=(ad(mv[prev:r])&0xFFFF)-1;prev=r;sw-=cum
 return ct+sw+sp-ix+s3+(A+b-1)*(b-A)//2-1+A
def main():
 in_dir=os.environ.get("MAKEFUN_INPUT_DIR","/input")
 try:names=os.listdir(in_dir)
 except OSError:names=()
 name=None
 for nm in names:
  if nm.endswith(".in"):name=nm;break
 if name is None:
  data=os.read(0,64);n=int(data) if data.strip() else 0
  ans=direct(n) if n<900000 else lehmer(n)
  os.write(1,str(ans).encode()+b"\n");os._exit(0)
 fd=os.open(in_dir+"/"+name,os.O_RDONLY);n=int(os.read(fd,64))
 ans=direct(n) if n<900000 else lehmer(n)
 out_dir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 fd=os.open(out_dir+"/"+name[:-3]+".out",os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644)
 os.write(fd,str(ans).encode()+b"\n");os._exit(0)
if __name__=="__main__":main()
