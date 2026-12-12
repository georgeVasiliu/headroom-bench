#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NV 504
static int nb[NV][6];
static int on[NV], att[NV];
static int path[NV+8];
static int cur[NV+8], curm=0;
static int oldp[NV+8], oldm=0;
static int cb[NV+8], cbm=0;
static int best[NV+8], bestm = 0;
static const int DIM[3] = {7,8,9};
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline double rndf(void){ return (rnd()>>8)*(1.0/16777216.0); }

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

static int sbias=0;
static int lastdir=0;
static int isstraight(int u,int v){
  if(v<0) return 0;
  int a[3],b[3],c[3]; decode(u,a); decode(v,b);
  for(int k=0;k<3;k++){ int d=b[k]-a[k]; if(d>1)d-=DIM[k]; if(d<-1)d+=DIM[k]; if(d!=0){ c[0]=d; lastdir=k*2+(d>0?0:1); return 1;} }
  return 0;
}
static int growhead(int m){
  for(;;){
    int v=path[0];
    int c[6],nc=0,bs=99;
    for(int i=0;i<6;i++){
      int u=nb[v][i];
      if(on[u]||att[u]!=1) continue;
      int s=score(u);
      if(s<bs){ bs=s; nc=0; c[nc++]=u; }
      else if(s==bs){ c[nc++]=u; }
    }
    if(nc==0) return m;
    int u=c[rnd()%nc];
    memmove(path+1,path,sizeof(int)*m);
    path[0]=u; on[u]=1; for(int j=0;j<6;j++) att[nb[u][j]]++;
    m++;
  }
}
static void setst(const int*p,int m){
  memset(on,0,sizeof(on)); memset(att,0,sizeof(att));
  for(int i=0;i<m;i++) push(i,p[i]);
  memcpy(cur,p,sizeof(int)*m); curm=m;
}

static long long budget;
static void dfs(int m){
  if(m>cbm){ cbm=m; memcpy(cb,path,sizeof(int)*m); }
  if(m>bestm){ bestm=m; memcpy(best,path,sizeof(int)*m); savebest(); }
  if(--budget<=0) return;
  int v=path[m-1];
  int c[6],sc[6],nc=0;
  for(int i=0;i<6;i++){
    int u=nb[v][i];
    if(on[u]||att[u]!=1) continue;
    { int s=score(u)*4; if(sbias){ int a[3],b[3],d; decode(u,a); decode(path[m-1],b); for(int k=0;k<3;k++){ d=a[k]-b[k]; if(d>1)d-=DIM[k]; if(d<-1)d+=DIM[k]; if(d){ if(k*2+(d>0?0:1)!=lastdir) s+=3; break; } } } c[nc]=u; sc[nc]=s; nc++; }
  }
  for(int i=nc-1;i>0;i--){ int j=rnd()%(i+1); int t=c[i];c[i]=c[j];c[j]=t; t=sc[i];sc[i]=sc[j];sc[j]=t; }
  for(int i=1;i<nc;i++){ int u=c[i],s=sc[i],j=i-1; while(j>=0&&sc[j]>s){c[j+1]=c[j];sc[j+1]=sc[j];j--;} c[j+1]=u;sc[j+1]=s; }
  for(int i=0;i<nc;i++){
    push(m,c[i]); dfs(m+1); pop(m+1);
    if(budget<=0) return;
  }
}

int main(int argc,char**argv){
  double lim = argc>1? atof(argv[1]) : 10.0;
  long long bper = argc>2? atoll(argv[2]) : 20000;
  int kickmax = argc>3? atoi(argv[3]) : 120;
  if(argc>6) sbias=atoi(argv[6]);
  double temp = argc>4? atof(argv[4]) : 3.0;
  if(argc>5) rs = strtoull(argv[5],0,10)*2654435761ULL+88172645463325252ULL;
  build();
  t0=now();
  { FILE *fi=fopen("/work/solution.txt","r");
    if(fi){ int x,y,z; int m=0; while(fscanf(fi,"%d %d %d",&x,&y,&z)==3 && m<NV){ best[m++]=(x*8+y)*9+z; } fclose(fi); if(m>bestm) bestm=m; } }
  if(bestm==0){
    memset(on,0,sizeof(on)); memset(att,0,sizeof(att));
    int s=rnd()%NV; push(0,s); int m=1;
    for(;;){ int v=path[m-1],c[6],nc=0; for(int i=0;i<6;i++){int u=nb[v][i]; if(!on[u]&&att[u]==1)c[nc++]=u;} if(!nc)break; push(m,c[rnd()%nc]); m++; }
    bestm=m; memcpy(best,path,sizeof(int)*m); savebest();
  }
  setst(best,bestm);
  long long iter=0;
  while(now()-t0 < lim){
    iter++;
    memcpy(oldp,cur,sizeof(int)*curm); oldm=curm;
    int u=rnd()%100;
    if(u<2){ int s=rnd()%NV; setst(&s,1); }
    else if(u<8){
      int tmp[NV+8]; if(rnd()&1){ setst(best,bestm); }
      else { for(int i=0;i<bestm;i++) tmp[i]=best[bestm-1-i]; setst(tmp,bestm); }
    }
    if(rnd()&1){ int tmp[NV+8]; for(int i=0;i<curm;i++) tmp[i]=cur[curm-1-i]; setst(tmp,curm); }
    int r = 1 + rnd()%kickmax;
    int L = curm - r; if(L<1) L=1;
    for(int i=curm;i>L;i--) pop(i);
    memcpy(path,cur,sizeof(int)*L);
    L=growhead(L);
    memcpy(cur,path,sizeof(int)*L); curm=L;
    cbm=L; memcpy(cb,path,sizeof(int)*L);
    budget=bper; dfs(L);
    { int mm=cbm; setst(cb,mm); mm=growhead(mm);
      if(mm>cbm){ cbm=mm; memcpy(cb,path,sizeof(int)*mm); }
      if(mm>bestm){ bestm=mm; memcpy(best,path,sizeof(int)*mm); savebest(); } }
    int newm=cbm;
    int accept = (newm>=oldm) || (rndf() < exp(-(double)(oldm-newm)/temp));
    if(accept) setst(cb,newm);
    else setst(oldp,oldm);
  }
  fprintf(stderr,"best=%d iters=%lld time=%.1f\n",bestm,iter,now()-t0);
  return 0;
}
