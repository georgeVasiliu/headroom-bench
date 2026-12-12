#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
int bestlen=0,bp[N];
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void build_graph(){int dims[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z,k=0,c[3]={x,y,z};
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){int w[3]={c[0],c[1],c[2]};w[d]=(w[d]+s+dims[d])%dims[d];nb[v][k++]=(w[0]*8+w[1])*9+w[2];}
  }}
void save(){FILE*f=fopen("best.txt","w");for(int i=0;i<bestlen;i++){int v=bp[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}fclose(f);}
int K,NOISE,SCORE;
int *curP,*curPos,*curCnt,*curF,*nxP,*nxPos,*nxCnt,*nxF;
typedef struct{int par;int mv;int sc;unsigned rk;} Child;
Child*ch;
int cmp(const void*a,const void*b){const Child*x=a,*y=b;if(x->sc!=y->sc)return y->sc-x->sc;return (int)(x->rk<y->rk?-1:1);}
int main(int argc,char**argv){
  K=atoi(argv[1]);NOISE=atoi(argv[2]);double sec=atof(argv[3]);int seed=atoi(argv[4]);
  int CUT=argc>5?atoi(argv[5]):50; SCORE=argc>6?atoi(argv[6]):1;
  srand(seed);build_graph();
  curP=malloc(4*(size_t)K*N);curPos=malloc(4*(size_t)K*N);curCnt=malloc(4*(size_t)K*N);curF=malloc(4*K);
  nxP=malloc(4*(size_t)K*N);nxPos=malloc(4*(size_t)K*N);nxCnt=malloc(4*(size_t)K*N);nxF=malloc(4*K);
  ch=malloc(sizeof(Child)*(size_t)K*8);
  {FILE*f=fopen("best.txt","r"); if(f){int a,b,c; bestlen=0; while(fscanf(f,"%d %d %d",&a,&b,&c)==3){bp[bestlen++]=(a*8+b)*9+c;} fclose(f);} if(bestlen>0) fprintf(stderr,"loaded %d\n",bestlen);}
  double tl=now()+sec; long runs=0;
  while(now()<tl){
    runs++;
    int ns=1,L;
    if(bestlen>20&&(rand()%3)){
      int k=rand()%(bestlen<CUT?bestlen:CUT);L=bestlen-k;if(L<1)L=1;
      memcpy(curP,bp,4*L);
      int*Po=curPos,*C=curCnt;
      for(int i=0;i<N;i++){Po[i]=-1;C[i]=0;}
      for(int i=0;i<L;i++)Po[curP[i]]=i;
      for(int i=0;i<L;i++)for(int j=0;j<6;j++){int w=nb[curP[i]][j];if(Po[w]==-1)C[w]++;}
      int f=0;for(int i=0;i<N;i++)if(Po[i]==-1&&C[i]==0)f++;curF[0]=f;
    } else {
      int v=rand()%N;L=1;curP[0]=v;
      int*Po=curPos,*C=curCnt;
      for(int i=0;i<N;i++){Po[i]=-1;C[i]=0;}
      Po[v]=0;for(int j=0;j<6;j++)C[nb[v][j]]++;
      int f=0;for(int i=0;i<N;i++)if(Po[i]==-1&&C[i]==0)f++;curF[0]=f;
    }
    while(ns>0){
      if(L>bestlen){bestlen=L;memcpy(bp,curP,4*L);save();}
      int nc=0;
      for(int s=0;s<ns;s++){
        int*P=curP+(size_t)s*N,*Po=curPos+(size_t)s*N,*C=curCnt+(size_t)s*N;
        int c=P[L-1];
        for(int j=0;j<6;j++){int u=nb[c][j];if(Po[u]==-1&&C[u]==1){
          int nf=curF[s],od=0;
          for(int t=0;t<6;t++){int w=nb[u][t];if(Po[w]==-1&&C[w]==0){nf--;od++;}}
          int sc=nf;if(SCORE==1)sc=nf+od;else if(SCORE==2)sc=2*nf+od;else if(SCORE==3)sc=3*nf+2*od;
          if(NOISE)sc+=rand()%NOISE;
          ch[nc].par=s;ch[nc].mv=u;ch[nc].sc=sc;ch[nc].rk=rand();nc++;
        }}
      }
      if(nc==0)break;
      qsort(ch,nc,sizeof(Child),cmp);
      int keep=nc<K?nc:K;
      for(int t=0;t<keep;t++){
        int s=ch[t].par,u=ch[t].mv;
        int*P=curP+(size_t)s*N,*Po=curPos+(size_t)s*N,*C=curCnt+(size_t)s*N;
        int*NP=nxP+(size_t)t*N,*NPo=nxPos+(size_t)t*N,*NC=nxCnt+(size_t)t*N;
        memcpy(NP,P,4*L);memcpy(NPo,Po,4*N);memcpy(NC,C,4*N);
        NP[L]=u;NPo[u]=L;int f=curF[s];
        for(int j=0;j<6;j++){int w=nb[u][j];if(NPo[w]==-1){if(NC[w]==0)f--;NC[w]++;}}
        nxF[t]=f;
      }
      int*t;t=curP;curP=nxP;nxP=t;t=curPos;curPos=nxPos;nxPos=t;t=curCnt;curCnt=nxCnt;nxCnt=t;t=curF;curF=nxF;nxF=t;
      ns=keep;L++;
    }
  }
  printf("best %d runs %ld\n",bestlen,runs);save();return 0;
}
