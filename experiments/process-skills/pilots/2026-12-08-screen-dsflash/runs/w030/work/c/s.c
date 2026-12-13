#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static int deg[N];
static int EU[6000], EV[6000], m;
static u64 sstate;
static inline u64 rnd(void){ sstate^=sstate<<13; sstate^=sstate>>7; sstate^=sstate<<17; return sstate; }
static inline int GET(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static inline void addE(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);
  deg[u]++; deg[v]++;
  EU[m]=u; EV[m]=v; m++;
}
static inline void delE(int idx){
  int u=EU[idx], v=EV[idx];
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63));
  deg[u]--; deg[v]--;
  EU[idx]=EU[m-1]; EV[idx]=EV[m-1]; m--;
}
static inline void clr(u64*M0,u64*M1,int x){ if(x<64) *M0&=~(1ULL<<x); else *M1&=~(1ULL<<(x-64)); }
/* does adding uv create a C4 or C5? (only cycles containing uv) */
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
      if(M0||M1) return 0;             /* u-a-b-v */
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
          if(M0||M1) return 0;         /* u-a-b-c-v */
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
/* full validation: C4 by popcount, C5 by path enumeration */
static int validate(void){
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){
    if(__builtin_popcountll(adj[u][0]&adj[v][0])+__builtin_popcountll(adj[u][1]&adj[v][1])>1) return 0;
  }
  /* C5: u-a-b-c-v with u~v */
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
static void setbest(void){
  if(!validate()){ fprintf(stderr,"INTERNAL INVALID m=%d\n",m); exit(1); }
  bestm=m; memcpy(BEU,EU,sizeof(int)*m); memcpy(BEV,EV,sizeof(int)*m);
}
int main(int argc,char**argv){
  sstate=argc>1?(u64)atoll(argv[1]):88172645463325252ULL;
  double tl=argc>2?atof(argv[2]):20.0;
  genpairs();
  clock_t t0=clock();
  int iter=0;
  static int CEU[6000],CEV[6000];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    memset(adj,0,sizeof(adj)); memset(deg,0,sizeof(deg)); m=0; shufflepairs();
    fill();
    if(m>bestm){ setbest(); savebest("/work/best.txt"); fprintf(stderr,"iter %d new best %d\n",iter,bestm); }
    int curm=m;
    memcpy(CEU,EU,sizeof(int)*m); memcpy(CEV,EV,sizeof(int)*m);
    int innerlimit=1500+(int)(rnd()%1500);
    for(int ii=0; ii<innerlimit; ii++){
      if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl) break;
      iter++;
      int r=3+(int)(rnd()%6);
      for(int q=0;q<r && m>0;q++){ int id=(int)(rnd()%(u64)m); delE(id); }
      fill();
      if(m>bestm){ setbest(); savebest("/work/best.txt"); fprintf(stderr,"iter %d new best %d\n",iter,bestm); }
      if(m>=curm){
        curm=m; memcpy(CEU,EU,sizeof(int)*m); memcpy(CEV,EV,sizeof(int)*m);
      } else if((rnd()%100)<20){
        curm=m; memcpy(CEU,EU,sizeof(int)*m); memcpy(CEV,EV,sizeof(int)*m);
      } else {
        memset(adj,0,sizeof(adj)); memset(deg,0,sizeof(deg)); m=0;
        for(int i=0;i<curm;i++) addE(CEU[i],CEV[i]);
      }
    }
  }
  fprintf(stderr,"final best %d\n",bestm);
  savebest("/work/best.txt");
  return 0;
}
