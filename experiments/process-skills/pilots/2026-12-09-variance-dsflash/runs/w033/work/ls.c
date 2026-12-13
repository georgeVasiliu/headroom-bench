#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 23
#define P 529
#define MAXT 40000
int tri[MAXT][3]; int nt=0;
int *tl[P]; int tcnt[P];
int tbuf[P][400];
int inS[P], cnt[MAXT], bad[P], sz=0, viol=0;
int bestS[P], bestsz=0;
static unsigned long long rs=1234567891011ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%n);}
int cmp3(const void*a,const void*b){const int*x=a,*y=b;for(int i=0;i<3;i++){if(x[i]!=y[i])return x[i]-y[i];}return 0;}
static inline void upd_bad(int t,int oldc){
  // bad[q] counts triples with cnt==2 containing q
  if(oldc==2){for(int i=0;i<3;i++)bad[tri[t][i]]--;}
  if(cnt[t]==2){for(int i=0;i<3;i++)bad[tri[t][i]]++;}
}
void addp(int p){
  inS[p]=1;sz++;
  for(int k=0;k<tcnt[p];k++){int t=tl[p][k];int o=cnt[t];cnt[t]=o+1;upd_bad(t,o);if(cnt[t]==3)viol++;}
}
void remp(int p){
  inS[p]=0;sz--;
  for(int k=0;k<tcnt[p];k++){int t=tl[p][k];int o=cnt[t];if(o==3)viol--;cnt[t]=o-1;upd_bad(t,o);}
}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  rs^=seed*2654435761ULL;
  static int all[MAXT*3];
  int na=0;
  for(int x=0;x<N;x++)for(int y=0;y<N;y++)for(int dx=-N;dx<=N;dx++)for(int dy=-N;dy<=N;dy++){
    if(!dx&&!dy)continue;int cx=x+3*dx,cy=y+3*dy;
    if(cx<0||cx>=N||cy<0||cy>=N)continue;
    int a=x*N+y,b=(x+dx)*N+(y+dy),c=cx*N+cy;
    int t[3]={a,b,c};
    for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)if(t[j]<t[i]){int z=t[i];t[i]=t[j];t[j]=z;}
    all[na++]=t[0];all[na++]=t[1];all[na++]=t[2];
  }
  // sort triples
  int m=na/3;
  // simple: create array of structs
  typedef struct{int a,b,c;} T3; T3*arr=malloc(sizeof(T3)*m);
  for(int i=0;i<m;i++){arr[i].a=all[3*i];arr[i].b=all[3*i+1];arr[i].c=all[3*i+2];}
  // qsort
  int cmpT(const void*A,const void*B){const T3*x=A,*y=B;if(x->a!=y->a)return x->a-y->a;if(x->b!=y->b)return x->b-y->b;return x->c-y->c;}
  qsort(arr,m,sizeof(T3),cmpT);
  for(int i=0;i<m;i++){ if(i>0&&arr[i].a==arr[i-1].a&&arr[i].b==arr[i-1].b&&arr[i].c==arr[i-1].c)continue;
    tri[nt][0]=arr[i].a;tri[nt][1]=arr[i].b;tri[nt][2]=arr[i].c;
    for(int j=0;j<3;j++) tbuf[tri[nt][j]][tcnt[tri[nt][j]]++]=nt;
    nt++; }
  free(arr);
  for(int p=0;p<P;p++) tl[p]=tbuf[p];
  fprintf(stderr,"nt=%d\n",nt);
  // greedy init: random order add if feasible
  for(int i=0;i<P;i++){inS[i]=0;bad[i]=0;}
  for(int t=0;t<nt;t++)cnt[t]=0;
  sz=0;viol=0;
  int order[P]; for(int i=0;i<P;i++)order[i]=i;
  for(int i=P-1;i>0;i--){int j=rndi(i+1);int z=order[i];order[i]=order[j];order[j]=z;}
  for(int i=0;i<P;i++){int p=order[i]; if(bad[p]==0) addp(p);}
  fprintf(stderr,"greedy sz=%d viol=%d\n",sz,viol);
  bestsz=sz; memcpy(bestS,inS,sizeof(inS));
  // LNS
  int snapshot[P]; int snapcnt[MAXT];
  long long iters=0;
  for(int iter=0;iter<3000000;iter++){
    iters++;
    // remove k random points
    int k=1+rndi(5);
    int removed[8];int nr=0;
    for(int j=0;j<k;j++){
      int p=rndi(P); if(!inS[p])continue;
      removed[nr++]=p; remp(p);
    }
    // repair
    while(1){
      int cand[P];int nc=0;
      for(int p=0;p<P;p++) if(!inS[p]&&bad[p]==0) cand[nc++]=p;
      if(nc==0)break;
      addp(cand[rndi(nc)]);
    }
    if(sz>bestsz){bestsz=sz;memcpy(bestS,inS,sizeof(inS));
      FILE*f=fopen("best.txt","w");for(int i=0;i<P;i++)if(bestS[i])fprintf(f,"%d %d\n",i/N,i%N);fclose(f);
      fprintf(stderr,"iter %d bestsz=%d\n",iter,bestsz);
    }
    if(viol!=0){fprintf(stderr,"BUG viol=%d\n",viol);return 1;}
  }
  printf("final bestsz=%d iters=%lld\n",bestsz,iters);
  return 0;
}
