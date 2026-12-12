#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int p[N]; static int m=0;
static unsigned char inS[N]; static int cnt[N];
static int sp[N], sm; static unsigned char sIn[N]; static int sCnt[N];
static inline void add_at(int idx,int w){ memmove(p+idx+1,p+idx,(m-idx)*sizeof(int)); p[idx]=w; m++; inS[w]=1; for(int i=0;i<6;i++)cnt[adj[w][i]]++; }
static inline void del_at(int idx){ int w=p[idx]; memmove(p+idx,p+idx+1,(m-idx-1)*sizeof(int)); m--; inS[w]=0; for(int i=0;i<6;i++)cnt[adj[w][i]]--; }
static int bad(const char*where){
  if(m==0) return 0;
  int seen[N]; memset(seen,0,sizeof seen);
  for(int i=0;i<m;i++){ if(inS[p[i]]!=1){printf("%s: inS wrong at %d\n",where,i);return 1;} if(seen[p[i]]++){printf("%s: dup at %d\n",where,i);return 1;} }
  for(int i=0;i+1<m;i++){ int ok=0; for(int k=0;k<6;k++) if(adj[p[i]][k]==p[i+1]) ok=1; if(!ok){printf("%s: not adj at %d (m=%d)\n",where,i,m);return 1;} }
  for(int i=0;i<m;i++){ int want=(m==1)?0:((i==0||i==m-1)?1:2); if(cnt[p[i]]!=want){printf("%s: cnt wrong at %d: %d vs %d (m=%d)\n",where,i,cnt[p[i]],want,m);return 1;} }
  return 0;
}
static void grow(void){
  if(m==0) add_at(0,rndint(N));
  for(;;){
    int cand[12]; int sc[12]; int nc=0;
    int ends[2]; int nends=(m==1)?1:2; ends[0]=p[0]; ends[1]=p[m-1];
    for(int ei=0;ei<nends;ei++){ int e=ends[ei];
      for(int i=0;i<6;i++){ int w=adj[e][i]; if(inS[w]||cnt[w]!=1) continue;
        int s=0; for(int j=0;j<6;j++){int u=adj[w][j]; if(!inS[u]&&cnt[u]==0)s++;}
        cand[nc]=w; sc[nc]=s; nc++; } }
    if(nc==0) return;
    int pick=0;
    if(rndd()<0.85){ for(int i=1;i<nc;i++) if(sc[i]>sc[pick]) pick=i; } else pick=rndint(nc);
    int w=cand[pick];
    int atfront; if(nends==1) atfront=1; else { atfront=0; for(int i=0;i<6;i++) if(adj[w][i]==p[0]) atfront=1; }
    if(atfront) add_at(0,w); else add_at(m,w);
  }
}
static int detour(void){
  if(m<3) return 0;
  int j=1+rndint(m-2);
  int a=p[j-1], b=p[j+1];
  int cand[4]; int nc=0;
  for(int i=0;i<6;i++){ int w=adj[a][i]; if(inS[w]||cnt[w]!=2) continue;
    int ok=0; for(int k=0;k<6;k++) if(adj[w][k]==b) ok=1;
    if(ok) cand[nc++]=w; }
  if(nc==0) return 0;
  int w=cand[rndint(nc)];
  del_at(j); add_at(j,w);
  return 1;
}
int main(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),k=0;
    adj[v][k++]=vid((x+1)%NX,y,z);adj[v][k++]=vid((x+NX-1)%NX,y,z);
    adj[v][k++]=vid(x,(y+1)%NY,z);adj[v][k++]=vid(x,(y+NY-1)%NY,z);
    adj[v][k++]=vid(x,y,(z+1)%NZ);adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);}
  memset(inS,0,N);memset(cnt,0,sizeof cnt);
  add_at(0,rndint(N)); grow(); if(bad("init"))return 1;
  for(long long it=0;it<3000000;it++){
    int oldm=m; double r=rndd();
    if(r<0.60){ int k=1+rndint(3); for(int i=0;i<k;i++) detour(); if(bad("detour"))return 1; }
    else if(r<0.80){ int k=1+rndint(25); if(k>m-1)k=m-1; for(int i=0;i<k;i++) del_at(m-1); if(bad("tailback"))return 1; }
    else if(r<0.95){ int k=1+rndint(25); if(k>m-1)k=m-1; for(int i=0;i<k;i++) del_at(0); if(bad("tailfront"))return 1; }
    else { int j=rndint(m); int k=1+rndint(10); if(j+k>m-1)k=m-1-j; if(k<1)k=1; for(int i=0;i<k;i++) del_at(j); if(bad("mid"))return 1; }
    grow(); if(bad("grow"))return 1;
    if(m<oldm && rndd()>=0.02){ m=sm; memcpy(p,sp,m*sizeof(int)); memcpy(inS,sIn,N); memcpy(cnt,sCnt,N*sizeof(int)); }
  }
  printf("all ok m=%d\n",m);
  return 0;
}
