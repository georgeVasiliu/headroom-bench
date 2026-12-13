#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int N,P;
int *tri; int nt=0;      // triples as 3 consecutive ints
int **tl; int *tcnt;
int *inS,*cnt,*bad; int sz=0,viol=0;
int *bestS,bestsz=0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
int cmpT(const void*A,const void*B){const int*x=A,*y=B;for(int i=0;i<3;i++)if(x[i]!=y[i])return x[i]-y[i];return 0;}
static inline void upd_bad(int t,int oldc){
  if(oldc==2)for(int i=0;i<3;i++)bad[tri[3*t+i]]--;
  if(cnt[t]==2)for(int i=0;i<3;i++)bad[tri[3*t+i]]++;
}
void addp(int p){ inS[p]=1;sz++; for(int k=0;k<tcnt[p];k++){int t=tl[p][k];int o=cnt[t];cnt[t]=o+1;upd_bad(t,o);if(cnt[t]==3)viol++;} }
void remp(int p){ inS[p]=0;sz--; for(int k=0;k<tcnt[p];k++){int t=tl[p][k];int o=cnt[t];if(o==3)viol--;cnt[t]=o-1;upd_bad(t,o);} }
int main(int argc,char**argv){
  N=argc>1?atoi(argv[1]):23; P=N*N;
  long long iters=argc>2?atoll(argv[2]):3000000;
  int seed=argc>3?atoi(argv[3]):1; rs^=seed*2654435761ULL;
  // enumerate triples
  int cap=P*400; int*arr=malloc(sizeof(int)*3*cap); int na=0;
  for(int x=0;x<N;x++)for(int y=0;y<N;y++)for(int dx=-N;dx<=N;dx++)for(int dy=-N;dy<=N;dy++){
    if(!dx&&!dy)continue; int cx=x+3*dx,cy=y+3*dy;
    if(cx<0||cx>=N||cy<0||cy>=N)continue;
    int a=x*N+y,b=(x+dx)*N+(y+dy),c=cx*N+cy;
    int t[3]={a,b,c};
    for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)if(t[j]<t[i]){int z=t[i];t[i]=t[j];t[j]=z;}
    if(na+3>3*cap){printf("cap\n");return 1;}
    arr[na++]=t[0];arr[na++]=t[1];arr[na++]=t[2];
  }
  int m=na/3;
  qsort(arr,m,3*sizeof(int),cmpT);
  tri=malloc(sizeof(int)*3*m); nt=0;
  for(int i=0;i<m;i++){ if(i>0&&!cmpT(&arr[3*i],&arr[3*(i-1)]))continue; memcpy(&tri[3*nt],&arr[3*i],3*sizeof(int)); nt++; }
  free(arr);
  tcnt=calloc(P,sizeof(int));
  for(int t=0;t<nt;t++)for(int i=0;i<3;i++)tcnt[tri[3*t+i]]++;
  tl=malloc(sizeof(int*)*P); int*pool=malloc(sizeof(int)*(size_t)3*nt); int off=0;
  for(int p=0;p<P;p++){tl[p]=pool+off;off+=tcnt[p];}
  int*fill=calloc(P,sizeof(int));
  for(int t=0;t<nt;t++)for(int i=0;i<3;i++){int p=tri[3*t+i];tl[p][fill[p]++]=t;}
  free(fill);
  inS=calloc(P,sizeof(int));cnt=calloc(nt,sizeof(int));bad=calloc(P,sizeof(int));bestS=malloc(P*sizeof(int));
  fprintf(stderr,"N=%d nt=%d maxdeg=%d\n",N,nt,*({int mx=0;for(int p=0;p<P;p++)if(tcnt[p]>mx)mx=tcnt[p];&mx;}));
  // init random greedy
  int*order=malloc(P*sizeof(int)); for(int i=0;i<P;i++)order[i]=i;
  for(int i=P-1;i>0;i--){int j=rndi(i+1);int z=order[i];order[i]=order[j];order[j]=z;}
  for(int i=0;i<P;i++) if(bad[order[i]]==0) addp(order[i]);
  bestsz=sz;memcpy(bestS,inS,P*sizeof(int));
  int *snap=malloc(P*sizeof(int));
  int tabu[P]; memset(tabu,0,sizeof(tabu)); long long tabuUntil=0;
  for(long long it=0;it<iters;it++){
    // ensure maximal
    int nc=0; int cand[4096];
    for(int p=0;p<P;p++) if(!inS[p]&&bad[p]==0) cand[nc++]=p;
    if(nc>0){ addp(cand[rndi(nc)]); if(sz>bestsz){bestsz=sz;memcpy(bestS,inS,P*sizeof(int));} continue; }
    if(sz>bestsz){bestsz=sz;memcpy(bestS,inS,P*sizeof(int));
      FILE*f=fopen("best.txt","w");for(int i=0;i<P;i++)if(bestS[i])fprintf(f,"%d %d\n",i/N,i%N);fclose(f);}
    // maximal. forced add a random non-member
    int p; int tries=0;
    do{ p=rndi(P); tries++; }while((inS[p]||tabu[p]>it)&&tries<50);
    if(inS[p]||tabu[p]>it) continue;
    memcpy(snap,inS,P*sizeof(int));
    int prevsz=sz;
    addp(p);
    int guard=0;
    while(viol>0&&guard<10000){
      guard++;
      // find a violated triple containing p preferably
      int t=-1;
      for(int k=0;k<tcnt[p];k++){int tt=tl[p][k];if(cnt[tt]==3){t=tt;break;}}
      if(t<0){for(int tt=0;tt<nt;tt++)if(cnt[tt]==3){t=tt;break;}}
      if(t<0)break;
      // choose among the 3 points one that is in S, !=p, not tabu: maximize #violated triples it breaks, tie random
      int bestq=-1,bestv=-1;
      for(int i=0;i<3;i++){int q=tri[3*t+i]; if(!inS[q])continue; if(q==p)continue;
        int v=0; for(int k=0;k<tcnt[q];k++){int tt=tl[q][k]; if(cnt[tt]==3)v++;}
        if(v>bestv||(v==bestv&&rndi(2))){bestv=v;bestq=q;}
      }
      if(bestq<0){ // must remove p
        bestq=p;
      }
      remp(bestq); tabu[bestq]=it+3+rndi(7);
    }
    if(sz<bestsz-0 && viol==0 && sz<bestsz){ }
    if(viol==0&&sz>bestsz){bestsz=sz;memcpy(bestS,inS,P*sizeof(int));
      FILE*f=fopen("best.txt","w");for(int i=0;i<P;i++)if(bestS[i])fprintf(f,"%d %d\n",i/N,i%N);fclose(f);
      fprintf(stderr,"it=%lld sz=%d\n",it,bestsz);
    }
  }
  printf("N=%d bestsz=%d\n",N,bestsz);
  FILE*f=fopen("best.txt","w");for(int i=0;i<P;i++)if(bestS[i])fprintf(f,"%d %d\n",i/N,i%N);fclose(f);
  return 0;
}
