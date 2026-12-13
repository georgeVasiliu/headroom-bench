#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
typedef long long ll;
static int L[N][N],pos[N][N],colpos[N][N],ps[N][N];
static ll total=0;
static inline int cyc2(int a,int b){const int*pa=pos[a];const int*Lb=L[b];int cnt=0;
  for(int x=0;x<N;x++){int y=Lb[pa[x]];if(y!=x&&Lb[pa[y]]==x)cnt++;}return cnt>>1;}
static void build_aux(void){for(int r=0;r<N;r++)for(int c=0;c<N;c++){pos[r][L[r][c]]=c;colpos[c][L[r][c]]=r;}}
static void full_score(void){total=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int v=cyc2(a,b);ps[a][b]=ps[b][a]=v;total+=v;}}
static void recompute_rows(const int*rows,int m){for(int i=0;i<m;i++){int r=rows[i];
  for(int s=0;s<N;s++)if(s!=r){int v=cyc2(r,s);total+=(ll)v-ps[r][s];ps[r][s]=v;ps[s][r]=v;}}}
int main(int argc,char**argv){
  unsigned seed=argc>1?atoi(argv[1]):1; double TL=argc>2?atof(argv[2]):10.0;
  int greedy=argc>3?atoi(argv[3]):1;
  srand(seed);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){int a=i/2,b=i%2,c=j/2,d=j%2;
    int aa=(a+(b?(10-c)%10:c))%10;L[i][j]=2*aa+((b+d)%2);}
  build_aux();full_score();
  int hist[200]; for(int i=0;i<200;i++)hist[i]=(int)total;
  clock_t t0=clock();long long it=0;int cyc[N];
  int dcount[41]; for(int i=0;i<41;i++)dcount[i]=0;
  ll start=total,best=total;
  while(1){
    if((it&255)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>TL)break;}
    int r1=rand()%N,r2=rand()%N; if(r1==r2)r2=(r2+1)%N;
    int x0=rand()%N,k=0,x=x0;
    do{cyc[k++]=x;x=L[r2][pos[r1][x]];}while(x!=x0&&k<N);
    if(k<2){it++;continue;}
    int ch[2]={r1,r2};
    /* save rows */
    int s1[N],s2[N]; memcpy(s1,L[r1],sizeof s1); memcpy(s2,L[r2],sizeof s2);
    ll old=total;
    for(int i=0;i<k;i++){int c=pos[r1][cyc[i]];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
    build_aux(); recompute_rows(ch,2);
    ll d=total-old; int di=(int)d+20; if(di<0)di=0; if(di>40)di=40; dcount[di]++;
    int accept;
    if(greedy) accept = (total>=old);
    else accept = (total>=old)||(total>=hist[it%200]);
    if(accept){ hist[it%200]=(int)total; if(total>best)best=total; }
    else { memcpy(L[r1],s1,sizeof s1); memcpy(L[r2],s2,sizeof s2); build_aux(); full_score(); hist[it%200]=(int)total; }
    it++;
  }
  printf("start=%lld best=%lld iters=%lld\n",start,best,it);
  for(int i=0;i<41;i++) if(dcount[i]) printf("d=%d : %d\n",i-20,dcount[i]);
  return 0;
}
