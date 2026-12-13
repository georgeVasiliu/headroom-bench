#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 4096
int D0,D1,D2,N;
int nbc[MAXN], nb[MAXN][6];
char inP[MAXN]; int adjIn[MAXN];
int dq[2*MAXN]; int head, plen;
int bestp[MAXN], blen;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline int V(int i){return dq[head+i];}
void save(const char* fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<blen;i++){int id=bestp[i];int z=id%(D2);int y=(id/D2)%D1;int x=id/(D1*D2);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static inline void addBack(int w){ dq[head+plen]=w; inP[w]=1; plen++; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]++; }
static inline void addFront(int w){ head--; dq[head]=w; inP[w]=1; plen++; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]++; }
static inline void remBack(){ plen--; int w=dq[head+plen]; inP[w]=0; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]--; }
static inline void remFront(){ int w=dq[head]; head++; plen--; inP[w]=0; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]--; }
static int JIT=100;
static int nodes; static long long nodebudget; static int stop;
static clock_t t0; static double tl;
void dfs(){
  if(plen>blen){blen=plen;for(int i=0;i<plen;i++)bestp[i]=V(i);save("dbest.txt");fprintf(stderr,"best %d nodes %d t=%.2f\n",blen,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);}
  if(nodes>nodebudget){stop=1;return;}
  if(((++nodes)&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl){stop=1;return;}
  int e1=V(plen-1), e2=V(0);
  int c1[6],n1=0,c2[6],n2=0;
  for(int j=0;j<nbc[e1];j++){int w=nb[e1][j]; if(!inP[w]&&adjIn[w]==1)c1[n1++]=w;}
  if(plen>1)for(int j=0;j<nbc[e2];j++){int w=nb[e2][j]; if(!inP[w]&&adjIn[w]==1)c2[n2++]=w;}
  if(n1+n2==0)return;
  int cand[12],side[12],nn=0;
  for(int j=0;j<n1;j++){cand[nn]=c1[j];side[nn]=0;nn++;}
  for(int j=0;j<n2;j++){cand[nn]=c2[j];side[nn]=1;nn++;}
  int score[12];
  for(int j=0;j<nn;j++){
    int t=cand[j];
    inP[t]=1; for(int q=0;q<nbc[t];q++)adjIn[nb[t][q]]++;
    int other = side[j]? V(plen-1):V(0);
    int m=0; for(int q=0;q<nbc[t];q++){int u=nb[t][q]; if(!inP[u]&&adjIn[u]==1&&u!=other)m++;}
    int m2=0; for(int q=0;q<nbc[other];q++){int u=nb[other][q]; if(!inP[u]&&adjIn[u]==1&&u!=t)m2++;}
    score[j]=(m+m2)*JIT+(int)(rnd()%JIT);
    inP[t]=0; for(int q=0;q<nbc[t];q++)adjIn[nb[t][q]]--;
  }
  for(int a=1;a<nn;a++){int s=score[a],c=cand[a],sd=side[a],b=a-1;while(b>=0&&score[b]>s){score[b+1]=score[b];cand[b+1]=cand[b];side[b+1]=side[b];b--;}score[b+1]=s;cand[b+1]=c;side[b+1]=sd;}
  for(int j=0;j<nn;j++){
    int t=cand[j];
    if(side[j]==0)addBack(t); else addFront(t);
    dfs();
    if(side[j]==0)remBack(); else remFront();
    if(stop)return;
  }
}
void reset(){ while(plen>0)remBack(); head=MAXN; }
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  tl=atof(argv[4]); rs=strtoull(argv[5],0,10);
  nodebudget=atoll(argv[6]); JIT=atoi(argv[7]);
  double seedprob=atof(argv[8]);
  N=D0*D1*D2;
  int dims[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int id=(x*D1+y)*D2+z,k=0; int c[3]={x,y,z};
    for(int d=0;d<3;d++){ if(dims[d]<=2)continue;
      int a[3]={x,y,z}; a[d]=(c[d]+1)%dims[d]; nb[id][k++]=(a[0]*D1+a[1])*D2+a[2];
      a[d]=(c[d]+dims[d]-1)%dims[d]; nb[id][k++]=(a[0]*D1+a[1])*D2+a[2];
    }
    nbc[id]=k;
  }
  memset(inP,0,sizeof inP); memset(adjIn,0,sizeof adjIn);
  blen=0; head=MAXN; plen=0; t0=clock(); nodes=0;
  if(argc>9){ FILE*sf=fopen(argv[9],"r"); int x,y,z; while(fscanf(sf,"%d %d %d",&x,&y,&z)==3){ bestp[blen++]=(x*D1+y)*D2+z; } fclose(sf); fprintf(stderr,"seeded blen=%d\n",blen); }
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    reset();
    if(blen>0 && (rnd()%1000)<(int)(seedprob*1000)){
      int keep=blen; int r=1+rnd()%40; keep-=r; if(keep<1)keep=1;
      int rev=rnd()&1;
      for(int i=0;i<keep;i++){int w=bestp[rev? blen-1-i : i]; addBack(w);}
      // occasionally also trim from front
      if((rnd()&3)==0){ int r2=1+rnd()%20; for(int i=0;i<r2&&plen>1;i++)remFront(); }
    } else addBack(rnd()%N);
    stop=0; nodebudget=nodes+atoll(argv[6]);
    dfs();
  }
  printf("final best %d nodes %d\n",blen,nodes);
  return 0;
}
