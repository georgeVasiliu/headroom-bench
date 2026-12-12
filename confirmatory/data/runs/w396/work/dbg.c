#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 32
static int N=10;
static int L[MAXN][MAXN], cnt[MAXN][MAXN];
static int total;
static int count_pair(int r1,int r2){
  int pos[MAXN];
  for(int c=0;c<N;c++) pos[L[r1][c]]=c;
  int k=0;
  for(int c=0;c<N;c++){ int c2=pos[L[r2][c]]; if(c2>c && pos[L[r2][c2]]==c) k++; }
  return k;
}
static int full_count(void){int t=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)t+=count_pair(a,b);return t;}
static void full_recount(void){total=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int k=count_pair(a,b);cnt[a][b]=cnt[b][a]=k;total+=k;}}
int main(){
  FILE*f=fopen("d10.txt","r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)fscanf(f,"%d",&L[i][j]);
  fclose(f);
  full_recount(); printf("total %d full %d\n",total,full_count());
  srand(7);
  for(int it=0;it<200;it++){
    int r1=rand()%N,r2=rand()%N; if(r1==r2) continue;
    int pos[MAXN],q[MAXN];
    for(int c=0;c<N;c++) pos[L[r1][c]]=c;
    for(int c=0;c<N;c++) q[L[r1][c]]=L[r2][c];
    int seen[MAXN]; memset(seen,0,sizeof(seen));
    int cs[MAXN],cl[MAXN],nc=0;
    for(int s=0;s<N;s++) if(!seen[s]){int t=s,len=0;while(!seen[t]){seen[t]=1;t=q[t];len++;} if(len>1){cs[nc]=s;cl[nc]=len;nc++;}}
    if(!nc) continue;
    int ci=rand()%nc,s0=cs[ci],len=cl[ci];
    int cols[MAXN]; int t=s0; for(int i=0;i<len;i++){cols[i]=pos[t];t=q[t];}
    int aff[2*MAXN],oa[2*MAXN],na=0;
    for(int x=0;x<N;x++) if(x!=r1){aff[na]=r1*MAXN+x;oa[na]=cnt[r1][x];na++;}
    for(int x=0;x<N;x++) if(x!=r2){aff[na]=r2*MAXN+x;oa[na]=cnt[r2][x];na++;}
    for(int i=0;i<len;i++){int c=cols[i];int tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    int delta=0;
    for(int i=0;i<na;i++){int code=aff[i];int a=code/MAXN,b=code%MAXN;int k=count_pair(a,b);cnt[a][b]=cnt[b][a]=k;delta+=k-oa[i];}
    total+=delta;
    if(total!=full_count()){printf("MISMATCH it %d total %d full %d delta %d r1 %d r2 %d len %d\n",it,total,full_count(),delta,r1,r2,len); return 1;}
  }

  srand(11);
  for(int it=0;it<200;it++){
    int c1=rand()%N,c2=rand()%N; if(c1==c2) continue;
    int pos[MAXN],q[MAXN];
    for(int r=0;r<N;r++) pos[L[r][c1]]=r;
    for(int r=0;r<N;r++) q[L[r][c1]]=L[r][c2];
    int seen[MAXN]; memset(seen,0,sizeof(seen));
    int cs[MAXN],cl[MAXN],nc=0;
    for(int s=0;s<N;s++) if(!seen[s]){int t=s,len=0;while(!seen[t]){seen[t]=1;t=q[t];len++;} if(len>1){cs[nc]=s;cl[nc]=len;nc++;}}
    if(!nc) continue;
    int ci=rand()%nc,s0=cs[ci],len=cl[ci];
    int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){rows[i]=pos[t];t=q[t];}
    for(int i=0;i<len;i++){int r=rows[i];int tmp=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=tmp;}
    full_recount();
    if(total!=full_count()){printf("COL MISMATCH\n");return 1;}
  }
  srand(13);
  for(int it=0;it<200;it++){
    int x=rand()%N,y=rand()%N; if(x==y) continue;
    int rowof[MAXN],q[MAXN];
    for(int r=0;r<N;r++) rowof[L[r][x]]=r;
    for(int r=0;r<N;r++) q[r]=rowof[L[r][y]];
    int seen[MAXN]; memset(seen,0,sizeof(seen));
    int cs[MAXN],cl[MAXN],nc=0;
    for(int s=0;s<N;s++) if(!seen[s]){int t=s,len=0;while(!seen[t]){seen[t]=1;t=q[t];len++;} if(len>1){cs[nc]=s;cl[nc]=len;nc++;}}
    if(!nc) continue;
    int ci=rand()%nc,s0=cs[ci],len=cl[ci];
    int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){rows[i]=t;t=q[t];}
    for(int i=0;i<len;i++){int r=rows[i];int tmp=L[r][x];L[r][x]=L[r][y];L[r][y]=tmp;}
    full_recount();
    /* check latin */
    int bad=0;
    for(int r=0;r<N;r++){int seen2[MAXN]={0}; for(int c=0;c<N;c++){ if(seen2[L[r][c]]) bad=1; seen2[L[r][c]]=1; }}
    for(int c=0;c<N;c++){int seen2[MAXN]={0}; for(int r=0;r<N;r++){ if(seen2[L[r][c]]) bad=1; seen2[L[r][c]]=1; }}
    if(bad){printf("SYM BAD LATIN it %d x %d y %d len %d\n",it,x,y,len);return 1;}
    if(total!=full_count()){printf("SYM MISMATCH\n");return 1;}
  }
  printf("all ok total %d\n",total);
  return 0;
}
