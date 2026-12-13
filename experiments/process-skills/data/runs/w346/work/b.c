#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
int bestlen=0, bp[N];
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void build_graph(){int dims[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z,k=0,c[3]={x,y,z};
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){int w[3]={c[0],c[1],c[2]};w[d]=(w[d]+s+dims[d])%dims[d];nb[v][k++]=(w[0]*8+w[1])*9+w[2];}
  }}
void save(){FILE*f=fopen("best.txt","w");for(int i=0;i<bestlen;i++){int v=bp[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}fclose(f);}
int K, SCORE;
int *curP,*curPos,*curCnt,*curF; // arrays K*N
int *nxP,*nxPos,*nxCnt,*nxF;
typedef struct{int par;int mv;int sc;unsigned rk;} Child;
Child *ch;
int cmp(const void*a,const void*b){const Child*x=a,*y=b; if(x->sc!=y->sc) return y->sc-x->sc; return (int)(x->rk<y->rk?-1:1);}
int main(int argc,char**argv){
  K=argc>1?atoi(argv[1]):2000;
  int reps=argc>2?atoi(argv[2]):1;
  SCORE=argc>3?atoi(argv[3]):0;
  srand(argc>4?atoi(argv[4]):1);
  build_graph();
  curP=malloc(sizeof(int)*(size_t)K*N);curPos=malloc(sizeof(int)*(size_t)K*N);curCnt=malloc(sizeof(int)*(size_t)K*N);curF=malloc(sizeof(int)*K);
  nxP=malloc(sizeof(int)*(size_t)K*N);nxPos=malloc(sizeof(int)*(size_t)K*N);nxCnt=malloc(sizeof(int)*(size_t)K*N);nxF=malloc(sizeof(int)*K);
  ch=malloc(sizeof(Child)*(size_t)K*8);
  for(int rep=0;rep<reps;rep++){
    int nstates=0;
    // layer 0: all starts
    for(int v=0;v<N && nstates<K;v++){
      int s=nstates++; int *P=curP+(size_t)s*N,*Po=curPos+(size_t)s*N,*C=curCnt+(size_t)s*N;
      for(int i=0;i<N;i++){Po[i]=-1;C[i]=0;}
      P[0]=v;Po[v]=0;int f=0;
      for(int j=0;j<6;j++){int w=nb[v][j];C[w]++;} 
      for(int i=0;i<N;i++)if(Po[i]==-1&&C[i]==0)f++;
      curF[s]=f;
    }
    int L=1;
    while(nstates>0){
      // record best
      for(int s=0;s<nstates;s++){ if(L>bestlen){bestlen=L;memcpy(bp,curP+(size_t)s*N,sizeof(int)*L);save();} }
      if(L>=N) break;
      int nc=0;
      for(int s=0;s<nstates;s++){
        int *P=curP+(size_t)s*N,*Po=curPos+(size_t)s*N,*C=curCnt+(size_t)s*N;
        int c=P[L-1];
        for(int j=0;j<6;j++){int u=nb[c][j]; if(Po[u]==-1&&C[u]==1){
          int nf=curF[s];
          for(int t=0;t<6;t++){int w=nb[u][t]; if(Po[w]==-1&&C[w]==0)nf--;}
          int od=0;
          for(int t=0;t<6;t++){int w=nb[u][t]; if(Po[w]==-1&&C[w]==0)od++;}
          int sc=nf;
          if(SCORE==1) sc=nf+od; else if(SCORE==2) sc=2*nf+od; else if(SCORE==3) sc=nf*3+od*2;
          ch[nc].par=s;ch[nc].mv=u;ch[nc].sc=sc;ch[nc].rk=rand();nc++;
        }}
      }
      if(nc==0) break;
      // partial sort top K by sc desc, rk asc
      int keep=nc<K?nc:K;
      // simple: full sort with qsort comparator
      qsort(ch,nc,sizeof(Child),cmp);
      for(int t=0;t<keep;t++){
        int s=ch[t].par,u=ch[t].mv;
        int *P=curP+(size_t)s*N,*Po=curPos+(size_t)s*N,*C=curCnt+(size_t)s*N;
        int *NP=nxP+(size_t)t*N,*NPo=nxPos+(size_t)t*N,*NC=nxCnt+(size_t)t*N;
        memcpy(NP,P,sizeof(int)*L); memcpy(NPo,Po,sizeof(int)*N); memcpy(NC,C,sizeof(int)*N);
        NP[L]=u;NPo[u]=L;int f=nxF[t]=curF[s];
        for(int j=0;j<6;j++){int w=nb[u][j]; if(NPo[w]==-1){ if(NC[w]==0)f--; NC[w]++; }}
        nxF[t]=f;
      }
      // swap
      int *t1=curP;curP=nxP;nxP=t1; t1=curPos;curPos=nxPos;nxPos=t1; t1=curCnt;curCnt=nxCnt;nxCnt=t1; int *t2=curF;curF=nxF;nxF=t2;
      nstates=keep; L++;
    }
  }
  printf("best %d\n",bestlen); save(); return 0;
}
