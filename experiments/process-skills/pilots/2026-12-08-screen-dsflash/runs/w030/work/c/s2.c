#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static int EU[6000], EV[6000], m;
static u64 sstate;
static inline u64 rnd(void){ sstate^=sstate<<13; sstate^=sstate>>7; sstate^=sstate<<17; return sstate; }
static inline double drnd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline int GET(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static inline void addE(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);
  EU[m]=u; EV[m]=v; m++;
}
static inline void delE(int idx){
  int u=EU[idx], v=EV[idx];
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63));
  EU[idx]=EU[m-1]; EV[idx]=EV[m-1]; m--;
}
static inline void clr(u64*M0,u64*M1,int x){ if(x<64) *M0&=~(1ULL<<x); else *M1&=~(1ULL<<(x-64)); }
static int feasible(int u,int v){
  if(GET(u,v)) return 0;
  int k,kk;
  for(k=0;k<2;k++){
    u64 w=adj[u][k];
    while(w){
      int a=k*64+__builtin_ctzll(w); w&=w-1;
      if(a==v) continue;
      u64 M0=adj[a][0]&adj[v][0], M1=adj[a][1]&adj[v][1];
      clr(&M0,&M1,u);
      if(M0||M1) return 0;
    }
  }
  for(k=0;k<2;k++){
    u64 w=adj[u][k];
    while(w){
      int a=k*64+__builtin_ctzll(w); w&=w-1;
      if(a==v) continue;
      for(kk=0;kk<2;kk++){
        u64 w2=adj[a][kk];
        while(w2){
          int b=kk*64+__builtin_ctzll(w2); w2&=w2-1;
          if(b==u||b==v) continue;
          u64 M0=adj[b][0]&adj[v][0], M1=adj[b][1]&adj[v][1];
          clr(&M0,&M1,u); clr(&M0,&M1,a); clr(&M0,&M1,b);
          if(M0||M1) return 0;
        }
      }
    }
  }
  return 1;
}
static int pairu[3000],pairv[3000],npairs;
static void genpairs(void){
  npairs=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ pairu[npairs]=i; pairv[npairs]=j; npairs++; }
}
static void shufflepairs(void){
  for(int i=npairs-1;i>0;i--){ int j=(int)(rnd()%(u64)(i+1));
    int t=pairu[i];pairu[i]=pairu[j];pairu[j]=t;
    t=pairv[i];pairv[i]=pairv[j];pairv[j]=t; }
}
static void fill(void){
  int added=1;
  while(added){
    added=0;
    shufflepairs();
    for(int i=0;i<npairs;i++){
      if(feasible(pairu[i],pairv[i])){ addE(pairu[i],pairv[i]); added=1; }
    }
  }
}
static int validate(void){
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){
    if(__builtin_popcountll(adj[u][0]&adj[v][0])+__builtin_popcountll(adj[u][1]&adj[v][1])>1) return 0;
  }
  for(int i=0;i<m;i++){
    int u=EU[i], v=EV[i];
    for(int k=0;k<2;k++){ u64 w=adj[u][k];
      while(w){ int a=k*64+__builtin_ctzll(w); w&=w-1; if(a==v) continue;
        for(int kk=0;kk<2;kk++){ u64 w2=adj[a][kk];
          while(w2){ int b=kk*64+__builtin_ctzll(w2); w2&=w2-1; if(b==u||b==v) continue;
            u64 M0=adj[b][0]&adj[v][0], M1=adj[b][1]&adj[v][1];
            clr(&M0,&M1,u); clr(&M0,&M1,a); clr(&M0,&M1,b);
            if(M0||M1) return 0; } } } }
  }
  return 1;
}
static int bestm=-1;
static int BEU[6000],BEV[6000];
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestm;i++) fprintf(f,"%d %d\n",BEU[i],BEV[i]);
  fclose(f);
}
static void setbest(const char*fn){
  if(!validate()){ fprintf(stderr,"INTERNAL INVALID m=%d\n",m); exit(1); }
  bestm=m; memcpy(BEU,EU,sizeof(int)*m); memcpy(BEV,EV,sizeof(int)*m);
  savebest(fn);
}
static void load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return;
  int u,v; memset(adj,0,sizeof adj); m=0;
  while(fscanf(f,"%d %d",&u,&v)==2){ addE(u,v); }
  fclose(f);
  fprintf(stderr,"loaded m=%d\n",m);
  if(m>bestm){ bestm=m; memcpy(BEU,EU,sizeof(int)*m); memcpy(BEV,EV,sizeof(int)*m); }
}
int main(int argc,char**argv){
  sstate=argc>1?(u64)atoll(argv[1]):88172645463325252ULL;
  double tl=argc>2?atof(argv[2]):20.0;
  genpairs();
  load("/work/best.txt");
  clock_t t0=clock();
  long iter=0;
  static int CEU[6000],CEV[6000];
  int curm;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    /* start from best-known with some perturbation, or empty */
    memset(adj,0,sizeof(adj)); m=0; shufflepairs();
    if(bestm>0 && drnd()<0.5){
      for(int i=0;i<bestm;i++) addE(BEU[i],BEV[i]);
      int r=2+(int)(rnd()%8);
      for(int q=0;q<r&&m>0;q++) delE(rnd()%m);
    }
    fill();
    if(m>bestm){ setbest("/work/best.txt"); fprintf(stderr,"iter %ld new best %d\n",iter,bestm); }
    curm=m;
    memcpy(CEU,EU,sizeof(int)*m); memcpy(CEV,EV,sizeof(int)*m);
    double temp=1.0;
    int innerlimit=800+(int)(rnd()%1600);
    for(int ii=0; ii<innerlimit; ii++){
      if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl) break;
      iter++;
      int mv=(int)(rnd()%10);
      if(mv<2){ /* vertex ruin */
        int v=(int)(rnd()%N);
        for(int q=m-1;q>=0;q--) if(EU[q]==v||EV[q]==v) delE(q);
      } else if(mv<3){
        int v=(int)(rnd()%N), w=(int)(rnd()%N);
        for(int q=m-1;q>=0;q--) if(EU[q]==v||EV[q]==v||EU[q]==w||EV[q]==w) delE(q);
      } else {
        int r=2+(int)(rnd()%8);
        for(int q=0;q<r && m>0;q++){ int id=(int)(rnd()%(u64)m); delE(id); }
      }
      fill();
      if(m>bestm){ setbest("/work/best.txt"); fprintf(stderr,"iter %ld new best %d\n",iter,bestm); }
      if(m>=curm || drnd()<exp((m-curm)/temp)){
        curm=m; memcpy(CEU,EU,sizeof(int)*m); memcpy(CEV,EV,sizeof(int)*m);
      } else {
        memset(adj,0,sizeof(adj)); m=0;
        for(int i=0;i<curm;i++) addE(CEU[i],CEV[i]);
      }
    }
  }
  fprintf(stderr,"final best %d\n",bestm);
  savebest("/work/best.txt");
  return 0;
}
