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

static unsigned char inS[N]; static int cnt[N];
static int curSize=0, curC=0;
static int stamp[N]; static int curstamp=0;
static int stack_[N];
static int bestm=0; static int bestp[N];

/* is u connected to v inside S? */
static int connected(int u,int v){
  if(u==v) return 1;
  curstamp++;
  int sp=0; stack_[sp++]=u; stamp[u]=curstamp;
  while(sp){
    int x=stack_[--sp];
    for(int i=0;i<6;i++){ int y=adj[x][i]; if(inS[y]&&stamp[y]!=curstamp){ if(y==v) return 1; stamp[y]=curstamp; stack_[sp++]=y; } }
  }
  return 0;
}

static void record(void){
  if(curC!=1) return;
  if(curSize<=bestm) return;
  /* extract path order */
  int start=-1;
  for(int v=0;v<N;v++) if(inS[v]&&cnt[v]==1){start=v;break;}
  if(start<0) return; /* cycle, shouldn't happen */
  int m=0, prev=-1, cur=start;
  while(1){
    bestp[m++]=cur;
    int nxt=-1;
    for(int i=0;i<6;i++){ int y=adj[cur][i]; if(inS[y]&&y!=prev){nxt=y;break;} }
    if(nxt<0) break;
    prev=cur; cur=nxt;
  }
  if(m==curSize){ bestm=m;
    FILE*f=fopen("sa_best.txt","w"); for(int i=0;i<bestm;i++){int v=bestp[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f);
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  double lambda = argc>2? atof(argv[2]) : 3.0;
  double T0 = argc>3? atof(argv[3]) : 1.2;
  double Tmin = argc>4? atof(argv[4]) : 0.15;
  if(argc>5) rs = (unsigned long long)atoll(argv[5])*2654435761ULL+88172645463325252ULL;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    adj[v][k++]=vid((x+1)%NX,y,z);
    adj[v][k++]=vid((x+NX-1)%NX,y,z);
    adj[v][k++]=vid(x,(y+1)%NY,z);
    adj[v][k++]=vid(x,(y+NY-1)%NY,z);
    adj[v][k++]=vid(x,y,(z+1)%NZ);
    adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  memset(inS,0,N); memset(cnt,0,N*sizeof(int)); memset(stamp,0,N*sizeof(int));
  clock_t t0=clock();
  long long it=0;
  double T=T0;
  int stepsPerCycle=2000000;
  double cool=exp(log(Tmin/T0)/stepsPerCycle);
  while(1){
    if((it&4095)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
    it++;
    T*=cool; if(T<Tmin){T=T0; /* reheat */ }
    int v=rndint(N);
    if(!inS[v]){
      int d=cnt[v];
      if(d>2) continue;
      int bad=0;
      for(int i=0;i<6;i++){int y=adj[v][i]; if(inS[y]&&cnt[y]>=2){bad=1;break;}}
      if(bad) continue;
      int dC;
      if(d==2){
        int u1=-1,u2=-1;
        for(int i=0;i<6;i++){int y=adj[v][i]; if(inS[y]){ if(u1<0)u1=y; else u2=y; }}
        if(connected(u1,u2)) continue;
        dC=-1;
      } else if(d==1) dC=0; else dC=1;
      double dE = -1.0 + lambda*dC;
      if(dE<=0 || rndd()<exp(-dE/T)){
        inS[v]=1; curSize++; curC+=dC;
        for(int i=0;i<6;i++) cnt[adj[v][i]]++;
        record();
      }
    } else {
      int d=cnt[v]; int dC;
      if(d==2) dC=1; else if(d==1) dC=0; else dC=-1;
      double dE = 1.0 + lambda*dC;
      if(dE<=0 || rndd()<exp(-dE/T)){
        inS[v]=0; curSize--; curC+=dC;
        for(int i=0;i<6;i++) cnt[adj[v][i]]--;
      }
    }
  }
  printf("best %d iters %lld\n",bestm,it);
  return 0;
}
