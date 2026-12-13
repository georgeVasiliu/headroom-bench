#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define A 7
#define B 8
#define C 9
#define N (A*B*C)
int nb[N][6];
int pos[N], adjIn[N];
int buf[N]; int head, plen;
int best[N], blen;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline int ID(int x,int y,int z){return (x*B+y)*C+z;}
static inline int V(int i){return buf[(head+i)%N];}
void save(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<blen;i++){int id=best[i];int z=id%C;int y=(id/C)%B;int x=id/(B*C);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
void addBack(int w){ buf[(head+plen)%N]=w; pos[w]=plen; plen++; for(int j=0;j<6;j++)adjIn[nb[w][j]]++; }
void addFront(int w){ head=(head-1+N)%N; buf[head]=w; for(int i=0;i<plen;i++)pos[buf[(head+1+i)%N]]=i+1; plen++; pos[w]=0; for(int j=0;j<6;j++)adjIn[nb[w][j]]++; }
void remBack(){ plen--; int w=buf[(head+plen)%N]; pos[w]=-1; for(int j=0;j<6;j++)adjIn[nb[w][j]]--; }
void remFront(){ int w=buf[head]; head=(head+1)%N; plen--; pos[w]=-1; for(int i=0;i<plen;i++)pos[buf[(head+i)%N]]=i; for(int j=0;j<6;j++)adjIn[nb[w][j]]--; }
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  int K = argc>2?atoi(argv[2]):8;
  rs = argc>3?strtoull(argv[3],0,10):12345;
  for(int x=0;x<A;x++)for(int y=0;y<B;y++)for(int z=0;z<C;z++){
    int id=ID(x,y,z),k=0;
    nb[id][k++]=ID((x+1)%A,y,z);nb[id][k++]=ID((x+A-1)%A,y,z);
    nb[id][k++]=ID(x,(y+1)%B,z);nb[id][k++]=ID(x,(y+B-1)%B,z);
    nb[id][k++]=ID(x,y,(z+1)%C);nb[id][k++]=ID(x,y,(z+C-1)%C);
  }
  memset(pos,-1,sizeof pos); memset(adjIn,0,sizeof adjIn);
  blen=0; head=0; plen=0;
  clock_t t0=clock();
  long long iter=0;
  while(1){
    while(plen>0)remBack();
    int s=rnd()%N; addBack(s);
    while(1){
      int c1[6],n1=0,c2[6],n2=0;
      int e1=V(plen-1), e2=V(0);
      for(int j=0;j<6;j++){int w=nb[e1][j]; if(pos[w]<0&&adjIn[w]==1)c1[n1++]=w;}
      if(plen>1)for(int j=0;j<6;j++){int w=nb[e2][j]; if(pos[w]<0&&adjIn[w]==1)c2[n2++]=w;}
      if(n1+n2==0)break;
      int w;
      if(n1&&n2){ if(rnd()&1) w=c1[rnd()%n1]; else w=c2[rnd()%n2]; }
      else if(n1) w=c1[rnd()%n1]; else w=c2[rnd()%n2];
      int atE1=0;
      for(int j=0;j<n1;j++)if(c1[j]==w){atE1=1;break;}
      if(atE1)addBack(w); else addFront(w);
    }
    iter++;
    if(plen>blen){blen=plen;for(int i=0;i<plen;i++)best[i]=V(i);save();fprintf(stderr,"best %d iter %lld t=%.2f\n",blen,iter,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
  }
  printf("final best %d iters %lld\n",blen,iter);
  return 0;
}
