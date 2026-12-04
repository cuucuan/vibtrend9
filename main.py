import json,os
e=os.getenv;I,O=e('MAKEFUN_INPUT_DIR','.'),e('MAKEFUN_OUTPUT_DIR','.')
f=[x for x in os.listdir(I)if'.in'in x][0];T,V=json.load(open(I+'/'+f)).values()
l=len;M=lambda x:sorted(x)[l(x)//2];x=max;R=range
L='insufficient_data no_change spike_recovery sustained_rise step_stable'.split()
r=1;o=None;s=sorted(V);n=l(s);h=x([s[n//4]*.55]+[(s[i]*s[i+1])**.5 for i in R(n-1)if s[i]and s[i+1]/s[i]>4 and s[i]<s[n*9//10]*.3])
A=[(t,v)for t,v in zip(T,V)if v>h]
if l(A)<15 or A[-1][0]-A[0][0]<14:r=0
else:
 t0=A[0][0];w=x(2,(A[-1][0]-t0)/18);D={}
 for t,v in A:D.setdefault(int((t-t0)/w),[]).append(v)
 K=sorted(D);B=[M(D[k])for k in K];BT=[t0+(k+.5)*w for k in K];S=[M(B[x(0,i-1):i+2])for i in R(l(B))];b=M(B[:3]);c=-1
 for i in R(1,l(S)):
  if S[i]>x(x(S[x(0,i-12):i]),B[i-1])*1.02 and S[i]>b*1.135 and(i+1>=l(S)or S[i+1]>b*1.135 or B[i+1]>b*1.2):c=i;break
 if c>=0:
  p=x(M(S[x(0,c-3):c]),b*.97);k=c
  while k>0 and S[k]>p*1.07:k-=1
  k=min(k,l(S)-2);c2=min(c+3,l(S)-1)
  if S[c2]>S[c]*1.05 and BT[c2]-BT[k]<=6*w and k<c2:
   sl=(S[c2]-S[k+1])/(BT[c2]-BT[k+1]);o=min(x(BT[k+1]-(S[k+1]-b)/sl,BT[k]-4.5*w),BT[c])
  elif BT[k+1]-BT[k]>2*w:o=BT[k+1]-5
  else:
   md=(p+S[c])/2;j=k+1
   while j<c and S[j]<md:j+=1
   o=BT[j-1]+(BT[j]-BT[j-1])*(md-S[j-1])/(S[j]-S[j-1])
  np=sum(a[0]>=o for a in A);nq=l(A)-np
  if np>=7 and A[-1][0]-A[nq][0]>=12 and nq>=6 and A[nq-1][0]-A[0][0]>=8:
   Q=B[c:];pk=x(S[c:]);en=M(S[-2:]);m=l(Q);R=(en-p)/(pk-p)if pk>p else 0;bv=x(B[c:]);bi=c+B[c:].index(bv)
   if bv>pk*1.08 and bi+2<l(B)and B[bi+2]<bv*.72:pk=bv;R=(en-p)/(pk-p)
   r=2 if R<.52 or en<p*1.13 else 3 if en>M(Q[m//3:2*m//3]or Q)*1.06 else 4
  else:r=0 if np<=5 else 1;o=None
json.dump({'label':L[r],'onset_time':o},open(O+'/'+f[:-3]+'.out','w'))
