#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int spf[N+1], primes[200], np, W[N+1];
static int sg[N+1], x[N+1], bx[N+1], T[N+1], bsg[N+1];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
long long bestE=1LL<<62;
void build(void){
  x[1]=1;
  for(int n=2;n<=N;n++) x[n]=sg[spf[n]]*x[n/spf[n]];
  int t=0; for(int m=1;m<=N;m++){ t+=x[m]; T[m]=t; }
}
long long obj(void){ long long e=0; for(int m=1;m<=N;m++) e+=(long long)W[m]*T[m]*T[m]; return e; }
long long dirE(void){ long long e=0; for(int d=1;d<=N;d++){int k=N/d,t=0; for(int m=1;m<=k;m++){t+=x[m*d]; e+=(long long)t*t;}} return e; }
void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
long long cd(void){
  long long cur=obj(); int imp=1;
  while(imp){ imp=0;
    for(int i=0;i<np;i++){
      sg[primes[i]]*=-1; build(); long long v=obj();
      if(v<cur){ cur=v; imp=1; } else { sg[primes[i]]*=-1; build(); }
    }
  }
  return cur;
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):1; if(!rs)rs=1;
  long long iters=argc>2?atoll(argv[2]):2000;
  const char*outf=argc>3?argv[3]:"mi.txt";
  int pmin=argc>4?atoi(argv[4]):1, pmax=argc>5?atoi(argv[5]):4;
  for(int i=2;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  np=0; for(int n=2;n<=N;n++) if(spf[n]==n) primes[np++]=n;
  for(int m=1;m<=N;m++) W[m]=N/m;
  long long curbest=1LL<<62;
  if(argc>6){ FILE*fi=fopen(argv[6],"r"); char buf[4096]; int n=0; if(fi){ while(fgets(buf,sizeof buf,fi)){ for(char*p=buf;*p;p++) if(*p==43||*p==45){ n++; if(n<=N) x[n]=(*p==43)?1:-1; } } fclose(fi);} if(n>=N){ for(int i=0;i<np;i++){ int p=primes[i]; int e=0,v=p; while(v<=N){ e+= (v==p); v*=p;} sg[p]=x[p]; } build(); curbest=obj(); memcpy(bsg,sg,sizeof sg); memcpy(bx,x,sizeof x); save(outf); fprintf(stderr,"init %lld\n",curbest);} }
  for(long long it=0;it<iters;it++){
    if(curbest==(1LL<<62) || (rnd()%8==0)){
      for(int i=0;i<np;i++) sg[primes[i]]=(rnd()&1)?1:-1;
    } else {
      memcpy(sg,bsg,sizeof sg);
      int r=pmin+(int)(rnd()%(pmax-pmin+1));
      for(int t=0;t<r;t++) sg[primes[rnd()%np]]*=-1;
    }
    build(); long long cur=cd();
    if(cur<curbest){ curbest=cur; memcpy(bsg,sg,sizeof sg); build();
      memcpy(bx,x,sizeof x); save(outf);
      fprintf(stderr,"it %lld multbest %lld dir %lld\n",it,curbest,dirE()); }
  }
  printf("best %lld\n",curbest);
  return 0;
}
