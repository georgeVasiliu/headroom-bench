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
static int bp[N]; static int bm=0;
static int sp[N], sm; static unsigned char sIn[N]; static int sCnt[N];

static inline int isadj(int u,int v){ for(int i=0;i<6;i++) if(adj[u][i]==v) return 1; return 0; }

static int validpath(int*np,int nm){
  static unsigned char tmp[N]; static int tc[N];
  memset(tmp,0,N); memset(tc,0,sizeof tc);
  for(int i=0;i<nm;i++){ if(tmp[np[i]]) return 0; tmp[np[i]]=1; }
  for(int i=0;i<nm;i++) for(int j=0;j<6;j++) tc[adj[np[i]][j]]++;
  for(int i=0;i<nm;i++){ int want=(nm==1)?0:((i==0||i==nm-1)?1:2);
    if(tc[np[i]]!=want) return 0;
    if(i+1<nm && !isadj(np[i],np[i+1])) return 0; }
  return 1;
}
static void rebuild(int*np,int nm){
  m=nm; memcpy(p,np,nm*sizeof(int));
  memset(inS,0,N); memset(cnt,0,N*sizeof(int));
  for(int i=0;i<nm;i++) inS[p[i]]=1;
  for(int i=0;i<nm;i++) for(int j=0;j<6;j++) cnt[adj[p[i]][j]]++;
}
static inline void add_at(int idx,int w){ memmove(p+idx+1,p+idx,(m-idx)*sizeof(int)); p[idx]=w; m++; inS[w]=1; for(int i=0;i<6;i++)cnt[adj[w][i]]++; }
static inline void del_at(int idx){ int w=p[idx]; memmove(p+idx,p+idx+1,(m-idx-1)*sizeof(int)); m--; inS[w]=0; for(int i=0;i<6;i++)cnt[adj[w][i]]--; }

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

/* ---------- reroute (k-opt) ---------- */
static unsigned char inR[N], freev[N], used[N];
static int rpa, rpb, rmaxd, rnodes, rbest;
static int rrpath[16], rbestp[16];

static int oknew(int w,int prev,int d){
  for(int i=0;i<6;i++){ int u=adj[w][i];
    if(inS[u] && u!=rpa && u!=rpb && !inR[u]) return 0; }
  for(int i=1;i<=d;i++){ int u=rrpath[i]; if(u==w) return 0; if(u==prev) continue; if(isadj(u,w)) return 0; }
  return 1;
}
static void rdfs(int cur,int d){
  if(rnodes++>1500) return;
  if(d>=1 && isadj(cur,rpb)){ if(d>rbest){ rbest=d; memcpy(rbestp,rrpath+1,d*sizeof(int)); } }
  if(d>=rmaxd) return;
  for(int i=0;i<6;i++){ int w=adj[cur][i];
    if(!freev[w]||used[w]) continue;
    if(!oknew(w,cur,d)) continue;
    used[w]=1; rrpath[d+1]=w; rdfs(w,d+1); used[w]=0; }
}
static int reroute(void){
  if(m<4) return 0;
  int i=1+rndint(m-3);
  int maxk=m-1-i; if(maxk>10)maxk=10;
  int k=1+rndint(maxk);
  rpa=p[i-1]; rpb=p[i+k];
  memset(inR,0,N);
  for(int t=0;t<k;t++) inR[p[i+t]]=1;
  for(int v=0;v<N;v++) freev[v] = (!inS[v])||inR[v];
  memset(used,0,N);
  rmaxd = k+2; if(rmaxd>8) rmaxd=8;
  rnodes=0; rbest=0;
  rrpath[0]=rpa;
  rdfs(rpa,0);
  if(rbest<1) return 0;
  int np[N]; int nm=0;
  for(int t=0;t<i;t++) np[nm++]=p[t];
  for(int t=0;t<rbest;t++) np[nm++]=rbestp[t];
  for(int t=i+k;t<m;t++) np[nm++]=p[t];
  if(!validpath(np,nm)) return 0;
  rebuild(np,nm);
  return 1;
}

static void save_state(void){ sm=m; memcpy(sp,p,m*sizeof(int)); memcpy(sIn,inS,N); memcpy(sCnt,cnt,N*sizeof(int)); }
static void load_state(void){ rebuild(sp,sm); }
static void writebest(void){ FILE*f=fopen("best3.txt","w"); for(int i=0;i<bm;i++){int v=bp[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f); }
static void restart(void){ memset(inS,0,N); memset(cnt,0,N*sizeof(int)); m=0; add_at(0,rndint(N)); grow(); if(m>bm){bm=m;memcpy(bp,p,m*sizeof(int));writebest();} }

int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=(unsigned long long)atoll(argv[2])*2654435761ULL+88172645463325252ULL;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),k=0;
    adj[v][k++]=vid((x+1)%NX,y,z);adj[v][k++]=vid((x+NX-1)%NX,y,z);
    adj[v][k++]=vid(x,(y+1)%NY,z);adj[v][k++]=vid(x,(y+NY-1)%NY,z);
    adj[v][k++]=vid(x,y,(z+1)%NZ);adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);}
  clock_t t0=clock();
  restart(); writebest();
  long long it=0,lastimp=0;
  while(1){
    it++;
    if((it&63)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
    save_state(); int oldm=m;
    double r=rndd();
    if(r<0.65){ reroute(); }
    else if(r<0.85){ int kk=1+rndint(20); if(kk>m-1)kk=m-1; int side=rndint(2); for(int t=0;t<kk;t++){ if(side) del_at(m-1); else del_at(0);} }
    else { int kk=1+rndint(4); if(kk>m-1)kk=m-1; for(int t=0;t<kk;t++) del_at(m-1); }
    grow();
    if(m>bm){ bm=m; memcpy(bp,p,m*sizeof(int)); writebest(); lastimp=it; }
    if(m>=oldm){}
    else if(rndd()<0.01){}
    else load_state();
    if(it-lastimp>60000){ restart(); lastimp=it; }
  }
  printf("best %d iters %lld\n",bm,it);
  writebest();
  return 0;
}
