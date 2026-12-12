#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NV 504
static int nb[NV][6];
static int on[NV], att[NV];
static int path[NV+8];
static int best[NV+8], bestm = 0;
static const int DIM[3] = {7,8,9};
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

static double t0;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void decode(int id,int*c){ c[2]=id%9; id/=9; c[1]=id%8; id/=8; c[0]=id; }

static void savebest(void){
  FILE*f=fopen("/work/solution.tmp","w");
  int i,c[3];
  for(i=0;i<bestm;i++){ decode(best[i],c); fprintf(f,"%d %d %d\n",c[0],c[1],c[2]); }
  fclose(f); rename("/work/solution.tmp","/work/solution.txt");
}

static void build(void){
  int x,y,z,k,d,id;
  for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){
    id=(x*8+y)*9+z; int n=0; int c[3]; c[0]=x;c[1]=y;c[2]=z;
    for(k=0;k<3;k++)for(d=-1;d<=1;d+=2){
      int c2[3]={c[0],c[1],c[2]};
      c2[k]=(c2[k]+d+DIM[k])%DIM[k];
      nb[id][n++]=(c2[0]*8+c2[1])*9+c2[2];
    }
  }
}

static inline void push(int m,int u){
  path[m]=u; on[u]=1;
  for(int j=0;j<6;j++) att[nb[u][j]]++;
}
static inline void pop(int m){
  int u=path[m-1]; on[u]=0;
  for(int j=0;j<6;j++) att[nb[u][j]]--;
}
static inline int score(int u){
  int s=0;
  for(int j=0;j<6;j++){ int w=nb[u][j]; if(!on[w] && att[w]==0) s++; }
  return s;
}

static int grow(int m){
  for(;;){
    int v=path[m-1];
    int c[6],nc=0,bs=99;
    for(int i=0;i<6;i++){
      int u=nb[v][i];
      if(on[u]||att[u]!=1) continue;
      int s=score(u);
      if(s<bs){ bs=s; nc=0; c[nc++]=u; }
      else if(s==bs){ c[nc++]=u; }
    }
    if(nc==0) return m;
    push(m,c[rnd()%nc]); m++;
  }
}

static long long budget;
static int abort_on_improve=0, improved=0;
static void dfs(int m){
  if(m>bestm){ bestm=m; memcpy(best,path,sizeof(int)*m); savebest(); improved=1; if(abort_on_improve) return; }
  if(--budget<=0) return;
  int v=path[m-1];
  int c[6],sc[6],nc=0;
  for(int i=0;i<6;i++){
    int u=nb[v][i];
    if(on[u]||att[u]!=1) continue;
    c[nc]=u; sc[nc]=score(u); nc++;
  }
  for(int i=nc-1;i>0;i--){ int j=rnd()%(i+1); int t=c[i];c[i]=c[j];c[j]=t; t=sc[i];sc[i]=sc[j];sc[j]=t; }
  for(int i=1;i<nc;i++){ int u=c[i],s=sc[i],j=i-1; while(j>=0&&sc[j]>s){c[j+1]=c[j];sc[j+1]=sc[j];j--;} c[j+1]=u;sc[j+1]=s; }
  for(int i=0;i<nc;i++){
    push(m,c[i]); dfs(m+1); pop(m+1);
    if(improved&&abort_on_improve) return;
    if(budget<=0) return;
  }
}

static void reset(void){ memset(on,0,sizeof(on)); memset(att,0,sizeof(att)); }

int main(int argc,char**argv){
  double lim = argc>1? atof(argv[1]) : 10.0;
  int mode = argc>2? atoi(argv[2]) : 2;
  long long bper = argc>3? atoll(argv[3]) : 20000;
  if(argc>4) rs = strtoull(argv[4],0,10)*2654435761ULL+88172645463325252ULL;
  build();
  t0=now();
  { FILE *fi=fopen("/work/solution.txt","r");
    if(fi){ int x,y,z; int m=0; while(fscanf(fi,"%d %d %d",&x,&y,&z)==3 && m<NV){ best[m++]=(x*8+y)*9+z; } fclose(fi); if(m>bestm) bestm=m; } }
  if(bestm==0){ reset(); int s=rnd()%NV; push(0,s); bestm=grow(1); memcpy(best,path,sizeof(int)*bestm); savebest(); }
  long long iter=0;
  int kickmax = argc>5? atoi(argv[5]) : 25;
  while(now()-t0 < lim){
    iter++;
    int r = 1 + rnd()%kickmax;
    if(bestm>2 && (rnd()%100) < 85){
      int L = bestm - r; if(L<1) L=1;
      reset();
      if(rnd()&1) for(int i=0;i<L;i++) push(i,best[i]);
      else for(int i=0;i<L;i++) push(i,best[bestm-1-i]);
      budget=bper; improved=0; abort_on_improve=(mode==3);
      dfs(L);
    } else {
      reset(); int s=rnd()%NV; push(0,s);
      budget=bper; improved=0; abort_on_improve=(mode==3);
      dfs(1);
    }
  }
  fprintf(stderr,"mode=%d best=%d iters=%lld time=%.1f\n",mode,bestm,iter,now()-t0);
  return 0;
}
