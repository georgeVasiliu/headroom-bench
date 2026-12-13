#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 20
int L[N][N], S[N][N], tot;
static inline int ps(int r1,int r2){
  int perm[N];
  for(int c=0;c<N;c++) perm[L[r1][c]]=L[r2][c];
  int k=0;
  for(int s=0;s<N;s++){int t=perm[s]; if(t!=s && perm[t]==s && s<t) k++;}
  return k;
}
void fullrecompute(){
  tot=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){S[a][b]=ps(a,b);tot+=S[a][b];}
}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int irand(int m){return (int)(rnd()%(unsigned long long)m);}
double urand(){return (rnd()>>11)*(1.0/9007199254740992.0);}

// row move: swap entries of two rows along a cycle; returns delta and applies
int colof[N];
int rowmove(int r1,int r2,int *cols,int *k){
  int perm[N];
  for(int c=0;c<N;c++){perm[L[r1][c]]=L[r2][c];colof[L[r1][c]]=c;}
  // cycle decomposition
  int seen[N];memset(seen,0,sizeof(seen));
  int start[20],len[20],nc=0;
  for(int s=0;s<N;s++) if(!seen[s]){
     int x=s,l=0;
     while(!seen[x]){seen[x]=1;x=perm[x];l++;}
     start[nc]=s;len[nc]=l;nc++;
  }
  int pick=irand(nc);
  if(len[pick]<2) return 0;
  int x=start[pick];*k=0;
  do{cols[(*k)++]=colof[x];x=perm[x];}while(x!=start[pick]);
  return 1;
}
void apply_swap(int r1,int r2,int *cols,int k){
  for(int i=0;i<k;i++){int c=cols[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
}
int delta_rows(int r1,int r2,int *cols,int k){
  int d=0;
  for(int x=0;x<N;x++){
    if(x==r1||x==r2) continue;
    int a=r1<x?r1:x, b=r1<x?x:r1; d-=S[a][b];
    a=r2<x?r2:x; b=r2<x?x:r2; d-=S[a][b];
  }
  apply_swap(r1,r2,cols,k);
  for(int x=0;x<N;x++){
    if(x==r1||x==r2) continue;
    int a=r1<x?r1:x, b=r1<x?x:r1; int v=ps(a,b); d+=v; S[a][b]=v;
    a=r2<x?r2:x; b=r2<x?x:r2; v=ps(a,b); d+=v; S[a][b]=v;
  }
  return d;
}
int main(int argc,char**argv){
  rs=strtoull(argv[1],0,10);
  double T0=atof(argv[2]), T1=atof(argv[3]);
  long iters=atol(argv[4]);
  // init: random latin square via cyclic + random row/col/sym perms
  { // init from D20 table: elements (i,e) i in Z10, e in Z2 ; index = 2*i+e
    for(int r=0;r<N;r++){int i=r/2,e=r%2;
      for(int c=0;c<N;c++){int j=c/2,f=c%2; int ni=(i+(e==0?j:-j))%10; if(ni<0)ni+=10; L[r][c]=2*ni+(e+f)%2;}}
  }
  fullrecompute();
  int best=tot;
  int bL[N][N];memcpy(bL,L,sizeof(L));
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int r1=irand(N),r2=irand(N); if(r1==r2) continue;
    int cols[N],k;
    if(irand(2)==0){
      if(!rowmove(r1,r2,cols,&k)) continue;
      int d=delta_rows(r1,r2,cols,k);
      if(d>=0||urand()<exp(d/T)){tot+=d; if(tot>best){best=tot;memcpy(bL,L,sizeof(L));}}
      else {apply_swap(r1,r2,cols,k); // revert: recompute S entries
        for(int x=0;x<N;x++){if(x==r1||x==r2)continue;int a=r1<x?r1:x,b=r1<x?x:r1;S[a][b]=ps(a,b);a=r2<x?r2:x;b=r2<x?x:r2;S[a][b]=ps(a,b);}
      }
    } else {
      int c1=r1,c2=r2;
      int perm[N],rowof[N];
      for(int r=0;r<N;r++){perm[L[r][c1]]=L[r][c2];rowof[L[r][c1]]=r;}
      int seen[N];memset(seen,0,sizeof(seen));int start[20],len[20],nc=0;
      for(int s=0;s<N;s++) if(!seen[s]){int x=s,l=0;while(!seen[x]){seen[x]=1;x=perm[x];l++;}start[nc]=s;len[nc]=l;nc++;}
      int pick=irand(nc); if(len[pick]<2) continue;
      int x=start[pick];k=0;int rows[N];
      do{rows[k++]=rowof[x];x=perm[x];}while(x!=start[pick]);
      int inr[N];for(int y=0;y<N;y++)inr[y]=0;for(int i=0;i<k;i++)inr[rows[i]]=1;
      int d=0;
      for(int a=0;a<N;a++)for(int b=a+1;b<N;b++) if(inr[a]||inr[b]) d-=S[a][b];
      for(int i=0;i<k;i++){int r=rows[i];int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
      for(int a=0;a<N;a++)for(int b=a+1;b<N;b++) if(inr[a]||inr[b]){int v=ps(a,b);d+=v;S[a][b]=v;}
      if(d>=0||urand()<exp(d/T)){tot+=d;if(tot>best){best=tot;memcpy(bL,L,sizeof(L));}}
      else{for(int i=0;i<k;i++){int r=rows[i];int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
        for(int a=0;a<N;a++)for(int b=a+1;b<N;b++) if(inr[a]||inr[b]) S[a][b]=ps(a,b);}
    }
  }
  printf("best %d\n",best);
  char fn[64];sprintf(fn,"best_%s_%d.txt",argv[1],best);
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,"%d%c",bL[r][c],c==N-1?'\n':' ');}
  fclose(f);
  return 0;
}
