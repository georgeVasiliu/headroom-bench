#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define MX 20
int N; int A[MX][MX],B[MX][MX],C[MX][MX],bestA[MX][MX],initA[MX][MX];
static unsigned long long s0,s1;
static inline unsigned long long rnd(){unsigned long long x=s0,y=s1;s0=y;x^=x<<23;s1=x^y^(x>>17)^(y>>26);return s1+y;}
static inline void setc(int r,int c,int v){A[r][c]=v;B[r][v]=c;C[c][v]=r;}
static int score(){int cnt=0;for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){int*a=A[r1],*b=A[r2],*p=B[r1];for(int c=0;c<N;c++){if(b[p[b[c]]]==a[c])cnt++;}}return cnt/2;}
int lst[MX];
static void mv(int t,int p,int q,int st){int k=0,i;
 if(t==0){int c=st;do{lst[k++]=c;c=B[p][A[q][c]];}while(c!=st);
  for(i=0;i<k;i++){c=lst[i];int x=A[p][c],y=A[q][c];setc(p,c,y);setc(q,c,x);}}
 else if(t==1){int r=st;do{lst[k++]=r;r=C[p][A[r][q]];}while(r!=st);
  for(i=0;i<k;i++){r=lst[i];int x=A[r][p],y=A[r][q];setc(r,p,y);setc(r,q,x);}}
 else{int r=st;do{lst[k++]=r;r=C[B[r][q]][p];}while(r!=st);
  for(i=0;i<k;i++){r=lst[i];int ca=B[r][p],cb=B[r][q];setc(r,ca,q);setc(r,cb,p);}}
}
static void wr(const char*fn){FILE*f=fopen(fn,"w");for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,"%d%s",bestA[r][c],c==N-1?"\n":" ");}fclose(f);}
int main(int argc,char**argv){
 N=atoi(argv[1]);s0=atoll(argv[2])*2654435761ULL+88172645463325252ULL;s1=0x9E3779B97F4A7C15ULL^s0;
 double tot=atof(argv[3]),T0=atof(argv[4]),T1=atof(argv[5]);int R=atoi(argv[6]);const char*init=argv[7],*out=argv[8];
 int hasinit=strcmp(init,"-")!=0;
 if(hasinit){FILE*f=fopen(init,"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&initA[r][c])!=1)return 1;fclose(f);}
 for(int i=0;i<20;i++)rnd();
 int best=-1;double per=tot/R;long long iters=0;
 for(int rr=0;rr<R;rr++){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)setc(r,c,hasinit?initA[r][c]:(r+c)%N);
  if(!hasinit)for(int i=0;i<3000;i++){int p=rnd()%N,q=rnd()%N;if(p==q)continue;mv(rnd()%3,p,q,rnd()%N);}
  int cur=score();int rbest=cur;
  if(cur>best){best=cur;memcpy(bestA,A,sizeof(A));wr(out);}
  double start=(double)clock()/CLOCKS_PER_SEC,T=T0;int dirty=0;
  for(long long it=0;;it++){
   if((it&4095)==0){double el=(double)clock()/CLOCKS_PER_SEC-start;if(el>=per)break;T=T0*pow(T1/T0,el/per);if(dirty){wr(out);dirty=0;}}
   int p=rnd()%N,q=rnd()%N;if(p==q)continue;int t=rnd()%3,st=rnd()%N;
   mv(t,p,q,st);int ns=score();int d=ns-cur;
   if(d>=0||(double)(rnd()>>11)/9007199254740992.0<exp(d/T)){cur=ns;if(cur>rbest)rbest=cur;if(cur>best){best=cur;memcpy(bestA,A,sizeof(A));dirty=1;}}
   else mv(t,p,q,st);
   iters++;
  }
  if(dirty)wr(out);
  printf("restart %d rbest %d final %d best %d\n",rr,rbest,cur,best);
 }
 printf("BEST %d iters %lld\n",best,iters);
 return 0;}
