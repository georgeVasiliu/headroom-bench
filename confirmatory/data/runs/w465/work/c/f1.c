#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N+1],p[3*N+4],z[3*N+4],C[N];
static long long E;
static unsigned rs=12345u;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}for(int i=1;i<=N;i++)p[N+i]=a[i];}
static inline int dsingle(int i){const int*pi=p+N+i;int ai=a[i],s=0;for(int k=1;k<N;k++){int t=pi[k]+pi[-k];int dc=-2*ai*t;s+=2*C[k]*dc+dc*dc;}return s;}
static inline int dpair(int i,int j){
  const int*pi=p+N+i; const int*pj=(j>0)?(p+N+j):(z+N);
  int ai=a[i], aj=(j>0)?a[j]:0;
  int k0 = (j>0)?(j>i?j-i:i-j):-1;
  int corr = (j>0)?4*ai*aj:0;
  int s=0;
  for(int k=1;k<N;k++){
    int u=pi[k]+pi[-k], v=pj[k]+pj[-k];
    int dc = -2*(ai*u+aj*v);
    if(k==k0) dc+=corr;
    s+=2*C[k]*dc+dc*dc;
  }
  return s;
}
static void flip(int i,int j){
  const int*pi=p+N+i; const int*pj=(j>0)?(p+N+j):(z+N);
  int ai=a[i], aj=(j>0)?a[j]:0;
  int k0=(j>0)?(j>i?j-i:i-j):-1; int corr=(j>0)?4*ai*aj:0;
  for(int k=1;k<N;k++){
    int u=pi[k]+pi[-k], v=pj[k]+pj[-k];
    int dc=-2*(ai*u+aj*v);
    if(k==k0) dc+=corr;
    E += 2*(long long)C[k]*dc + (long long)dc*dc;
    C[k]+=dc;
  }
  a[i]=-ai; p[N+i]=-ai;
  if(j>0){a[j]=-aj;p[N+j]=-aj;}
}
static long long gbestE; static int gbest[N+1]; static const char*outf;
static void save(void){FILE*f=fopen(outf,"w");for(int i=1;i<=N;i++)fputc(gbest[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void note(long long e,const char*tag,double t){
  if(e<gbestE){gbestE=e;for(int i=1;i<=N;i++)gbest[i]=a[i];save();
    fprintf(stderr,"%s t=%.1f E=%lld F=%.3f\n",tag,t,e,31684.0/(2.0*e));}
}
int main(int argc,char**argv){
  double t1=atof(argv[1]), t2=atof(argv[2]); rs=(unsigned)strtoul(argv[3],0,10);
  int stag=atoi(argv[4]); int tmin=atoi(argv[5]), tmax=atoi(argv[6]);
  outf=argv[7];
  memset(z,0,sizeof z);
  clock_t t0=clock(); gbestE=(long long)1<<62;
  int mv[92], mj[92];
  for(int i=1;i<=88;i++){mv[i]=i;mj[i]=179-i;}
  mv[89]=89;mj[89]=0; mv[90]=90;mj[90]=0;
  static int tabu[N+2]; memset(tabu,0,sizeof tabu);
  /* phase 1: family tabu */
  for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
  for(int i=1;i<=88;i++) a[179-i]=((i+1)&1)?a[i]:-a[i]; /* (-1)^{i+1} */
  recompute(); note(E,"fam-init",0);
  long long locBest=E; int lastImp=0; memset(tabu,0,sizeof tabu);
  for(long long it=1;;it++){
    if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>t1) break;
    int bi=0,bv=1<<30;
    for(int q=1;q<=90;q++){
      if(tabu[q]>it) continue;
      int d=dpair(mv[q],mj[q]);
      if(d<bv){bv=d;bi=q;}
    }
    if(!bi) bi=1+(int)(rnd()%90);
    flip(mv[bi],mj[bi]);
    tabu[bi]=(int)(it+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(E<locBest){locBest=E;lastImp=it;note(E,"fam",(double)(clock()-t0)/CLOCKS_PER_SEC);}
    if(it-lastImp>stag){
      for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
      for(int i=1;i<=88;i++) a[179-i]=((i+1)&1)?a[i]:-a[i];
      recompute(); locBest=E; lastImp=it; memset(tabu,0,sizeof tabu);
    }
  }
  fprintf(stderr,"phase1 best=%lld\n",gbestE);
  /* phase 2: unrestricted tabu from best */
  for(int i=1;i<=N;i++)a[i]=gbest[i];
  recompute(); locBest=E; lastImp=0; memset(tabu,0,sizeof tabu);
  for(long long it=1;;it++){
    if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>t1+t2) break;
    int bi=0,bv=1<<30;
    for(int i=1;i<=N;i++){
      int d=dsingle(i);
      if(tabu[i]>it && E+d>=locBest) continue;
      if(d<bv){bv=d;bi=i;}
    }
    if(!bi) bi=1+(int)(rnd()%N);
    flip(bi,0);
    tabu[bi]=(int)(it+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(E<locBest){locBest=E;lastImp=it;note(E,"pol",(double)(clock()-t0)/CLOCKS_PER_SEC);}
    if(it-lastImp>stag*4){ break; }
  }
  printf("E=%lld F=%.3f\n",gbestE,31684.0/(2.0*gbestE));
  return 0;
}
