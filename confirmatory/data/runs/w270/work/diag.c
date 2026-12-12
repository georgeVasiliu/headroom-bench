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
static int stamp[N]; static int curstamp=0; static int stack_[N];
static int connected(int u,int v){ if(u==v)return 1; curstamp++; int sp=0; stack_[sp++]=u; stamp[u]=curstamp;
  while(sp){int x=stack_[--sp]; for(int i=0;i<6;i++){int y=adj[x][i]; if(inS[y]&&stamp[y]!=curstamp){ if(y==v)return 1; stamp[y]=curstamp; stack_[sp++]=y;}}}
  return 0;}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):5.0;
  double lambda=argc>2?atof(argv[2]):3.0;
  double T=argc>3?atof(argv[3]):0.3;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),k=0;
    adj[v][k++]=vid((x+1)%NX,y,z);adj[v][k++]=vid((x+NX-1)%NX,y,z);
    adj[v][k++]=vid(x,(y+1)%NY,z);adj[v][k++]=vid(x,(y+NY-1)%NY,z);
    adj[v][k++]=vid(x,y,(z+1)%NZ);adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);}
  memset(inS,0,N); memset(cnt,0,N*sizeof(int)); memset(stamp,0,N*sizeof(int));
  clock_t t0=clock(); long long it=0; int maxsize=0, bestvalid=0; int minC=1000;
  while(1){
    if((it&4095)==0){double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit)break;}
    it++;
    int v=rndint(N);
    if(!inS[v]){ int d=cnt[v]; if(d>2) continue; {int bad=0; for(int i=0;i<6;i++){int y=adj[v][i]; if(inS[y]&&cnt[y]>=2){bad=1;break;}} if(bad)continue;} int dC;
      if(d==2){int u1=-1,u2=-1; for(int i=0;i<6;i++){int y=adj[v][i]; if(inS[y]){if(u1<0)u1=y;else u2=y;}} if(connected(u1,u2))continue; dC=-1;}
      else if(d==1)dC=0; else dC=1;
      double dE=-1.0+lambda*dC;
      if(dE<=0||rndd()<exp(-dE/T)){ inS[v]=1;curSize++;curC+=dC; for(int i=0;i<6;i++)cnt[adj[v][i]]++;
        if(curC<minC)minC=curC; if(curSize>maxsize)maxsize=curSize; if(curC==1&&curSize>bestvalid)bestvalid=curSize; }
    } else { int d=cnt[v]; int dC; if(d==2)dC=1; else if(d==1)dC=0; else dC=-1;
      double dE=1.0+lambda*dC;
      if(dE<=0||rndd()<exp(-dE/T)){ inS[v]=0;curSize--;curC+=dC; for(int i=0;i<6;i++)cnt[adj[v][i]]--; } }
  }
  printf("iters %lld maxsize %d bestvalid %d minC %d finalSize %d finalC %d\n",it,maxsize,bestvalid,minC,curSize,curC);
  return 0;
}
