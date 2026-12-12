#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NV 504
static int nb[NV][6];
static int on[NV], att[NV];
static int path[NV+8];
static const int DIM[3]={7,8,9};
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static double t0;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void decode(int id,int*c){ c[2]=id%9; id/=9; c[1]=id%8; id/=8; c[0]=id; }
static int bestm=0, bestpath[NV+8]; static int beststeps[NV+8], bestp=0;
static void savebest(void){
  FILE*f=fopen("/work/solution.tmp","w"); int i,c[3];
  for(i=0;i<bestm;i++){ decode(bestpath[i],c); fprintf(f,"%d %d %d\n",c[0],c[1],c[2]); }
  fclose(f); rename("/work/solution.tmp","/work/solution.txt");
}
static void build(void){
  int x,y,z,k,d,id;
  for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){
    id=(x*8+y)*9+z; int n=0,c[3]; c[0]=x;c[1]=y;c[2]=z;
    for(k=0;k<3;k++)for(d=-1;d<=1;d+=2){ int c2[3]={c[0],c[1],c[2]}; c2[k]=(c2[k]+d+DIM[k])%DIM[k]; nb[id][n++]=(c2[0]*8+c2[1])*9+c2[2]; }
  }
}
/* simulate steps[] applied cyclically with period p from origin; return prefix length */
static int sim(const int*steps,int p){
  memset(on,0,sizeof(on)); memset(att,0,sizeof(att));
  int c[3]={0,0,0};
  int id=(0*8+0)*9+0;
  path[0]=id; on[id]=1; for(int j=0;j<6;j++) att[nb[id][j]]++;
  int m=1;
  for(;m<NV;m++){
    int s=steps[(m-1)%p]; int k=s/2, d=(s%2)?-1:1;
    c[k]=(c[k]+d+DIM[k])%DIM[k];
    int u=(c[0]*8+c[1])*9+c[2];
    if(on[u]||att[u]!=1) break;
    path[m]=u; on[u]=1; for(int j=0;j<6;j++) att[nb[u][j]]++;
  }
  return m;
}
int main(int argc,char**argv){
  double lim=argc>1?atof(argv[1]):10.0;
  int maxp=argc>2?atoi(argv[2]):6;
  build(); t0=now();
  { FILE*fi=fopen("/work/solution.txt","r"); if(fi){int x,y,z,m=0;while(fscanf(fi,"%d %d %d",&x,&y,&z)==3&&m<NV)bestpath[m++]=(x*8+y)*9+z; fclose(fi); if(m>bestm)bestm=m;} }
  int steps[16];
  long long evals=0;
  for(int p=1;p<=maxp;p++){
    long long tot=1; for(int i=0;i<p;i++) tot*=6;
    for(long long code=0;code<tot;code++){
      long long t=code; for(int i=0;i<p;i++){ steps[i]=t%6; t/=6; }
      int m=sim(steps,p); evals++;
      if(m>bestm){ bestm=m; memcpy(bestpath,path,sizeof(int)*m); memcpy(beststeps,steps,sizeof(int)*p); bestp=p; savebest();
        fprintf(stderr,"p=%d m=%d steps:",p,m); for(int i=0;i<p;i++) fprintf(stderr,"%d",steps[i]); fprintf(stderr,"\n"); }
      if(now()-t0>lim) goto done;
    }
  }
  done:
  fprintf(stderr,"best=%d evals=%lld t=%.1f\n",bestm,evals,now()-t0);
  return 0;
}
