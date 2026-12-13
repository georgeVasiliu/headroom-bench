#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rs=12345;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static unsigned char inS[N]; static int cnt[N]; static int size=0, C=0, edges2=0;
static int stamp[N]; static int curstamp=0; static int stk[N];
static int connected(int u,int v){ if(u==v)return 1; curstamp++; int sp=0; stk[sp++]=u; stamp[u]=curstamp;
  while(sp){int x=stk[--sp]; for(int i=0;i<6;i++){int y=adj[x][i]; if(inS[y]&&stamp[y]!=curstamp){ if(y==v)return 1; stamp[y]=curstamp; stk[sp++]=y;}}}
  return 0;}
static int lab[N];
int main(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),k=0;
    adj[v][k++]=vid((x+1)%NX,y,z);adj[v][k++]=vid((x+NX-1)%NX,y,z);
    adj[v][k++]=vid(x,(y+1)%NY,z);adj[v][k++]=vid(x,(y+NY-1)%NY,z);
    adj[v][k++]=vid(x,y,(z+1)%NZ);adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);}
  for(int it=0;it<200000;it++){
    int v=rndint(N);
    if(!inS[v]){ int d=cnt[v]; if(d>2) continue; int dC;
      if(d==2){int u1=-1,u2=-1; for(int i=0;i<6;i++){int y=adj[v][i]; if(inS[y]){if(u1<0)u1=y;else u2=y;}} if(connected(u1,u2))continue; dC=-1;}
      else if(d==1)dC=0; else dC=1;
      inS[v]=1;size++;C+=dC;edges2+=2*d; for(int i=0;i<6;i++)cnt[adj[v][i]]++;
    } else { int d=cnt[v]; int dC; if(d==2)dC=1; else if(d==1)dC=0; else dC=-1;
      inS[v]=0;size--;C+=dC;edges2-=2*d; for(int i=0;i<6;i++)cnt[adj[v][i]]--;
    }
    /* full check */
    memset(lab,0,sizeof lab); int nc=0, maxdeg=0;
    for(int s=0;s<N;s++) if(inS[s]&&!lab[s]){ nc++; int sp=0; stk[sp++]=s; lab[s]=nc;
      while(sp){int x=stk[--sp]; int dg=0; for(int i=0;i<6;i++){int y=adj[x][i]; if(inS[y]){dg++; if(!lab[y]){lab[y]=nc; stk[sp++]=y;}}} if(dg>maxdeg)maxdeg=dg;} }
    int e=0; for(int s=0;s<N;s++) if(inS[s]) e+=cnt[s]; e/=2;
    int cyc = e - (size-nc);
    if(C!=nc || cyc!=0 || maxdeg>2){ printf("it=%d size=%d trackedC=%d realC=%d cycles=%d maxdeg=%d\n",it,size,C,nc,cyc,maxdeg); return 1;}
  }
  printf("ok size=%d C=%d\n",size,C);
  return 0;
}
