#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NS 177
#define MS 89
static int a[NS], C[NS];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int x[MS];
static void build(void){ // from x
  for(int t=0;t<MS;t++){a[88-t]=x[t]; a[88+t]=((t&1)?-1:1)*x[t];}
}
static void recompute(void){
  E=0;for(int k=1;k<NS;k++){int c=0;for(int i=0;i+k<NS;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
}
static inline long long dmove(int t,int*sk){
  int u=88-t,v=88+t; long long S=0,Q=0;
  int au=a[u], av=(t? a[v]:0);
  for(int k=1;k<NS;k++){
    int s=0;
    if(u+k<NS)s+=au*a[u+k];
    if(u-k>=0)s+=a[u-k]*au;
    if(t){
      if(v+k<NS)s+=av*a[v+k];
      if(v-k>=0)s+=a[v-k]*av;
    }
    sk[k]=s; S+=(long long)C[k]*s; Q+=(long long)s*s;
  }
  return -4*S+4*Q;
}
static int skbuf[NS];
static inline void applymove(int t){
  int u=88-t,v=88+t;
  for(int k=1;k<NS;k++) C[k]-=2*skbuf[k];
  a[u]=-a[u]; if(t)a[v]=-a[v]; x[t]=-x[t];
}
int bestE; int bestx[MS];
static void savebest(const char*out){int sav[NS];memcpy(sav,a,sizeof a);build();FILE*f=fopen(out,"w");for(int i=0;i<NS;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);memcpy(a,sav,sizeof a);}
int main(int argc,char**argv){
  double tl=atof(argv[1]); rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  int tenure0=atoi(argv[3]), tvar=atoi(argv[4]); const char*out=argv[5];
  clock_t t0=clock();
  bestE=1<<30;
  long long step=0; static long long tabu[MS];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    for(int t=0;t<MS;t++)x[t]=(rnd()&1)?1:-1;
    build(); recompute();
    memset(tabu,0,sizeof tabu);
    for(int s=1;s<=400000;s++){
      step++;
      long long bd=(1LL<<60);int bt=-1;
      for(int t=0;t<MS;t++){
        long long d=dmove(t,skbuf);
        if(tabu[t]>step && !(E+d<bestE)) continue;
        if(d<bd){bd=d;bt=t;}
      }
      if(bt<0)break;
      dmove(bt,skbuf); applymove(bt); E+=bd;
      tabu[bt]=step+tenure0+(int)(rnd()%(unsigned)(tvar+1));
      if(E<bestE){bestE=(int)E;memcpy(bestx,x,sizeof x);
        int sav[NS];memcpy(sav,a,sizeof a);build();
        FILE*f=fopen(out,"w");for(int i=0;i<NS;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
        memcpy(a,sav,sizeof a);
        fprintf(stderr,"E177=%d MF177=%.4f t=%.1f\n",bestE,(double)NS*NS/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC);}
    }
  }
  fprintf(stderr,"RESULT best=%d MF=%.4f steps=%lld\n",bestE,(double)NS*NS/(2.0*bestE),step);
  return 0;
}
