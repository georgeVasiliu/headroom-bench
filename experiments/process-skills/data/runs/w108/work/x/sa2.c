#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef N
#define N 20
#endif

int L[N][N];
int pos[N][N];
int pc[N][N];
int colmask[N];           // bitmask of symbols present in column
long long total=0;

static inline int count_pair(int r,int s){
  int c2=0;
  const int *Lr=L[r];
  for(int c=0;c<N;c++){
    int cc=pos[s][Lr[c]];
    if(cc>c && pos[s][Lr[cc]]==c) c2++;
  }
  return c2;
}
void rebuild(){
  for(int r=0;r<N;r++)for(int s=0;s<N;s++)pc[r][s]=0;
  total=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int v=count_pair(r,s);pc[r][s]=pc[s][r]=v;total+=v;}
}
void setpos_row(int r){for(int c=0;c<N;c++)pos[r][L[r][c]]=c;}
void buildmask(){
  for(int c=0;c<N;c++){int m=0;for(int r=0;r<N;r++)m|=1<<L[r][c];colmask[c]=m;}
}
void load(const char*fn){
  FILE*f=fopen(fn,"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){ if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad file\n");exit(1);} }
  fclose(f);
  for(int r=0;r<N;r++)setpos_row(r);
  buildmask();
  rebuild();
}
void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}
  fclose(f);
}
static unsigned long long rngstate;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline double urand(){return (xr()>>11)*(1.0/9007199254740992.0);}
static inline int irand(int n){return (int)(xr()%(unsigned long long)n);}

/* Kuhn matching on subset S of columns; assign row r's symbols (in S) to columns S.
   allowed(sym,c): sym not in colmask[c] (with row r removed already). */
int Scols[64], Ssym[64];
int matchSymOfCol[64];   // column j (index in S) -> symbol index in S, or -1
int matchColOfSym[64];
int adj[64][64];         // adj[i][j]=1 symbol i can go to col j
int vis[64], visstamp=0;
int tryk(int i){
  for(int jj=0;jj<N;jj++){
    if(!adj[i][jj]||vis[jj]==visstamp)continue;
    vis[jj]=visstamp;
    if(matchSymOfCol[jj]==-1 || tryk(matchSymOfCol[jj])){
      matchSymOfCol[jj]=i; matchColOfSym[i]=jj; return 1;
    }
  }
  return 0;
}
void shuffleint(int*a,int n){for(int i=n-1;i>0;i--){int j=irand(i+1);int t=a[i];a[i]=a[j];a[j]=t;}}

int main(int argc,char**argv){
  const char*seedfn=argv[1];
  const char*outfn=argv[2];
  long long iters=atoll(argv[3]);
  double T0=atof(argv[4]), T1=atof(argv[5]);
  rngstate=argc>6?strtoull(argv[6],0,10):88172645463325252ULL;
  load(seedfn);
  long long besttot=total;
  save(outfn);
  fprintf(stderr,"start %lld\n",total);
  int cols[64]; int oldv[2][64]; int perm[64];
  int roworder[N]; int symidx[64];
  int nreheat = 6;
  for(int cyc=0;cyc<nreheat;cyc++){
    double T=T0*pow(T1/T0,(double)cyc/(nreheat-1));
    fprintf(stderr,"cycle %d T %.2f cur %lld best %lld\n",cyc,T,total,besttot);
    for(long long it=0;it<iters;it++){
      int mv=irand(100);
      int r1=irand(N), r2;
      if(mv<60){
        /* small move: two rows, k columns, permute pairs */
        r2=irand(N); if(r2==r1) continue;
        int k = 2+ (irand(10)<7?0: (irand(10)<5?1:2));
        for(int i=0;i<k;i++){int c,dup;do{c=irand(N);dup=0;for(int j=0;j<i;j++)if(cols[j]==c){dup=1;break;}}while(dup);cols[i]=c;}
        for(int i=0;i<k;i++)perm[i]=i;
        for(int i=k-1;i>0;i--){int j=irand(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
        for(int i=0;i<k;i++){oldv[0][i]=L[r1][cols[i]];oldv[1][i]=L[r2][cols[i]];}
        for(int i=0;i<k;i++){L[r1][cols[perm[i]]]=oldv[0][i];L[r2][cols[perm[i]]]=oldv[1][i];}
        int ok=1;
        for(int i=0;i<k&&ok;i++){int c=cols[i];int m=0;for(int rr=0;rr<N;rr++){int b=1<<L[rr][c];if(m&b){ok=0;break;}m|=b;}}
        if(!ok){for(int i=0;i<k;i++){L[r1][cols[i]]=oldv[0][i];L[r2][cols[i]]=oldv[1][i];}continue;}
        setpos_row(r1);setpos_row(r2);
        for(int c=0;c<N;c++){}
        /* delta */
        long long oldsum=0,newsum=0;int nv[64],nr[64],cnt=0;
        for(int s=0;s<N;s++){if(s==r1)continue;oldsum+=pc[r1][s];int v=count_pair(r1,s);nv[cnt]=v;nr[cnt]=s;cnt++;}
        for(int s=0;s<N;s++){if(s==r2||s==r1)continue;oldsum+=pc[r2][s];int v=count_pair(r2,s);nv[cnt]=v;nr[cnt]=s;cnt++;}
        oldsum+=pc[r1][r2];{int v=count_pair(r1,r2);nv[cnt]=v;nr[cnt]=r2;cnt++;}
        for(int i=0;i<cnt;i++)newsum+=nv[i];
        long long ntot=total-oldsum+newsum;
        int acc=(ntot>=total);
        if(!acc&&T>0){if(urand()<exp((double)(ntot-total)/T))acc=1;}
        if(acc){
          for(int s=0;s<N;s++){if(s==r1)continue;int v=count_pair(r1,s);pc[r1][s]=pc[s][r1]=v;}
          for(int s=0;s<N;s++){if(s==r2)continue;int v=count_pair(r2,s);pc[r2][s]=pc[s][r2]=v;}
          total=ntot; buildmask();
          if(total>besttot){besttot=total;save(outfn);fprintf(stderr,"cyc %d it %lld total %lld\n",cyc,it,total);}
        } else {
          for(int i=0;i<k;i++){L[r1][cols[i]]=oldv[0][i];L[r2][cols[i]]=oldv[1][i];}
          setpos_row(r1);setpos_row(r2);
        }
      } else {
        /* big move: reassign row r1 on a subset of k columns using random matching */
        int k;
        int q=irand(100);
        if(q<30)k=2+irand(2);
        else if(q<55)k=4+irand(3);
        else if(q<80)k=6+irand(6);
        else k=N;
        for(int i=0;i<k;i++){int c,dup;do{c=irand(N);dup=0;for(int j=0;j<i;j++)if(cols[j]==c){dup=1;break;}}while(dup);cols[i]=c;}
        /* symbols of row r1 in these columns */
        for(int i=0;i<k;i++){symidx[i]=L[r1][cols[i]];}
        /* allowed: symbol sym at column c if sym not in colmask[c] after removing row r1's entry */
        for(int i=0;i<k;i++){
          for(int j=0;j<k;j++){
            int c=cols[j]; int sym=symidx[i];
            int m = colmask[c] & ~(1<<L[r1][c]);
            adj[i][j] = ((m>>sym)&1)?0:1;
          }
        }
        /* random order of symbols; Kuhn */
        for(int j=0;j<k;j++)matchSymOfCol[j]=-1;
        int oi[64]; for(int i=0;i<k;i++)oi[i]=i; shuffleint(oi,k);
        int okall=1;
        for(int t=0;t<k;t++){int i=oi[t];visstamp++;if(!tryk(i)){okall=0;break;}}
        if(!okall)continue;
        /* apply: column cols[j] gets symbol symidx[matchSymOfCol[j]] */
        for(int i=0;i<k;i++)oldv[0][i]=L[r1][cols[i]];
        for(int j=0;j<k;j++)L[r1][cols[j]]=symidx[matchSymOfCol[j]];
        setpos_row(r1); buildmask();
        long long oldsum=0,newsum=0;
        for(int s=0;s<N;s++){if(s==r1)continue;oldsum+=pc[r1][s];newsum+=count_pair(r1,s);}
        long long ntot=total-oldsum+newsum;
        int acc=(ntot>=total);
        if(!acc&&T>0){if(urand()<exp((double)(ntot-total)/T))acc=1;}
        if(acc){
          for(int s=0;s<N;s++){if(s==r1)continue;int v=count_pair(r1,s);pc[r1][s]=pc[s][r1]=v;}
          total=ntot;
          if(total>besttot){besttot=total;save(outfn);fprintf(stderr,"cyc %d it %lld total %lld\n",cyc,it,total);}
        } else {
          for(int i=0;i<k;i++)L[r1][cols[i]]=oldv[0][i];
          setpos_row(r1);buildmask();
        }
      }
    }
  }
  save(outfn);
  fprintf(stderr,"final best %lld\n",besttot);
  return 0;
}
