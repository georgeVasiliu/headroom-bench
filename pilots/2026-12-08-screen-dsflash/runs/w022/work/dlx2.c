#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define SZ (N*N)
#define MAXP 40000
#define MAXN (MAXP*7+SZ+10)
static int shapes[8][7][2]; static int nsh=0;
static int pcells[MAXP][7]; static int np=0;
static int L[MAXN],R[MAXN],U[MAXN],D[MAXN],C[MAXN],S[MAXN];
static int rowid[MAXN];
static int NN;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned)n);}
static void canon(int s[7][2]){for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){if(s[b][1]<s[a][1]||(s[b][1]==s[a][1]&&s[b][0]<s[a][0])){int t0=s[a][0],t1=s[a][1];s[a][0]=s[b][0];s[a][1]=s[b][1];s[b][0]=t0;s[b][1]=t1;}}}
static void addshape(int s[7][2]){ for(int i=0;i<nsh;i++){int eq=1;for(int j=0;j<7;j++){if(shapes[i][j][0]!=s[j][0]||shapes[i][j][1]!=s[j][1]){eq=0;break;}} if(eq)return;} for(int j=0;j<7;j++){shapes[nsh][j][0]=s[j][0];shapes[nsh][j][1]=s[j][1];} nsh++; }
static void buildshapes(){
  int c0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  for(int r=0;r<4;r++){
    for(int j=0;j<7;j++){int x=c0[j][0],y=c0[j][1]; c0[j][0]=y; c0[j][1]=-x;}
    int mnx=99,mny=99; for(int j=0;j<7;j++){if(c0[j][0]<mnx)mnx=c0[j][0]; if(c0[j][1]<mny)mny=c0[j][1];}
    int s[7][2]; for(int j=0;j<7;j++){s[j][0]=c0[j][0]-mnx;s[j][1]=c0[j][1]-mny;}
    canon(s); addshape(s);
    int m[7][2]; for(int j=0;j<7;j++){m[j][0]=-s[j][0];m[j][1]=s[j][1];}
    int ax=99,ay=99; for(int j=0;j<7;j++){if(m[j][0]<ax)ax=m[j][0]; if(m[j][1]<ay)ay=m[j][1];}
    int s2[7][2]; for(int j=0;j<7;j++){s2[j][0]=m[j][0]-ax;s2[j][1]=m[j][1]-ay;}
    canon(s2); addshape(s2);
  }
}
static void buildplacements(){
  for(int s=0;s<nsh;s++)for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    int ok=1; int cells[7];
    for(int j=0;j<7;j++){int xx=x+shapes[s][j][0], yy=y+shapes[s][j][1]; if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;} cells[j]=yy*N+xx;}
    if(!ok)continue;
    for(int j=0;j<7;j++)pcells[np][j]=cells[j];
    np++;
  }
}
static void cover(int c){
  L[R[c]]=L[c]; R[L[c]]=R[c];
  for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; S[C[j]]--; }
}
static void uncover(int c){
  for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ S[C[j]]++; U[D[j]]=j; D[U[j]]=j; }
  L[R[c]]=c; R[L[c]]=c;
}
static int sol[MAXP]; static int soln=0;
static int bestsol[MAXP]; static int bestn=0;
static long long nodes=0, nodelimit=0;
static int stopf=0;
static int holesmax=0;
static int search(int holesleft){
  if(stopf)return 0;
  if(++nodes>nodelimit){stopf=1;return 0;}
  if(R[0]==0){ if(soln>bestn){bestn=soln; memcpy(bestsol,sol,soln*sizeof(int)); fprintf(stderr,"new best %d (holes %d) nodes=%lld\n",bestn,SZ-7*bestn,nodes);} return 0; }
  int best=-1,bestsz=1000000;
  for(int c=R[0];c!=0;c=R[c]){ if(S[c]<bestsz){bestsz=S[c];best=c; if(bestsz<=1)break;} }
  if(bestsz==0){
    if(holesleft<=0)return 0;
    cover(best);
    int r=search(holesleft-1);
    uncover(best);
    return r;
  }
  cover(best);
  for(int i=D[best];i!=best;i=D[i]){
    sol[soln++]=rowid[i];
    for(int j=R[i];j!=i;j=R[j]) cover(C[j]);
    int r=search(holesleft);
    for(int j=L[i];j!=i;j=L[j]) uncover(C[j]);
    soln--;
    if(r)return 1;
    if(stopf)break;
  }
  uncover(best);
  if(stopf)return 0;
  if(holesleft>0){
    cover(best);
    int r=search(holesleft-1);
    uncover(best);
    if(r)return 1;
  }
  return 0;
}
int main(int argc,char**argv){
  buildshapes(); buildplacements();
  int holes=atoi(argv[1]);
  nodelimit=atoll(argv[2]);
  double tlim=atof(argv[3]);
  if(argc>4) rngs=strtoull(argv[4],0,10)*2654435761ULL+999;
  clock_t t0=clock();
  /* build DLX */
  memset(S,0,sizeof(int)*(SZ+1));
  L[0]=R[0]=0; NN=1;
  for(int c=1;c<=SZ;c++){
    C[NN]=NN; S[NN]=0; U[NN]=D[NN]=NN;
    /* insert at position: random-ish order -> just append */
    L[NN]=L[0]; R[NN]=0; R[L[0]]=NN; L[0]=NN;
    NN++;
  }
  int colbase=1;
  for(int p=0;p<np;p++){
    int first=NN;
    for(int j=0;j<7;j++){
      int col=colbase+pcells[p][j];
      int nd=NN++;
      C[nd]=col; rowid[nd]=p; S[col]++;
      /* insert below U[col] */
      U[nd]=U[col]; D[nd]=col; D[U[col]]=nd; U[col]=nd;
      if(j==0){L[nd]=nd;R[nd]=nd;}
      else { L[nd]=L[first]; R[nd]=first; R[L[first]]=nd; L[first]=nd; }
    }
  }
  fprintf(stderr,"nodes=%d rows=%d\n",NN,np);
  /* randomize vertical order in each column */
  for(int c=1;c<=SZ;c++){
    int cnt=S[c]; if(cnt<2)continue;
    int *arr=malloc(cnt*sizeof(int)); int k=0;
    for(int i=D[c];i!=c;i=D[i]) arr[k++]=i;
    for(int i=cnt-1;i>0;i--){int j=rndint(i+1); int t=arr[i];arr[i]=arr[j];arr[j]=t;}
    /* relink */
    U[c]=c; D[c]=c;
    for(int i=0;i<cnt;i++){int nd=arr[i]; U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd;}
    free(arr);
  }
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim)break;
    nodes=0; stopf=0; soln=0;
    int r=search(holes);
    if(r){
      fprintf(stderr,"FOUND holes=%d pieces=%d nodes=%lld\n",holes,bestn,nodes);
      FILE*f=fopen("dlxbest.txt","w");
      fprintf(f,"%d\n",bestn);
      for(int i=0;i<bestn;i++){int p=bestsol[i]; for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[p][j]%N,pcells[p][j]/N); fprintf(f,"\n");}
      fclose(f);
      return 0;
    }
    fprintf(stderr,"no solution holes=%d nodes=%lld\n",holes,nodes);
    break;
  }
  return 0;
}
