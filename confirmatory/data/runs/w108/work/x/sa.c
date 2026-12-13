#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20

int L[N][N];
int pos[N][N];       // pos[r][s]=column of symbol s in row r
int pc[N][N];        // intercalate count for row pair (r,s), symmetric
long long total=0;

static inline int count_pair(int r,int s){
  int c2=0;
  const int *Lr=L[r], *Ls=L[s];
  for(int c=0;c<N;c++){
    int cc=pos[s][Lr[c]];
    if(cc>c && pos[s][Lr[cc]]==c) c2++;
  }
  return c2;
}
void rebuild(){
  total=0;
  for(int r=0;r<N;r++)for(int s=0;s<N;s++)pc[r][s]=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int v=count_pair(r,s);pc[r][s]=pc[s][r]=v;total+=v;}
}
void setpos_row(int r){for(int c=0;c<N;c++)pos[r][L[r][c]]=c;}
void load(const char*fn){
  FILE*f=fopen(fn,"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){ if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad file\n");exit(1);} }
  fclose(f);
  for(int r=0;r<N;r++)setpos_row(r);
  rebuild();
}
void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}
  fclose(f);
}
static inline int valid_cols(int *cols,int k){
  static int seen[N]; static int stamp[N]; static int cur=0;
  for(int i=0;i<k;i++){
    int c=cols[i]; cur++;
    for(int r=0;r<N;r++){int v=L[r][c]; if(stamp[v]==cur) return 0; stamp[v]=cur;}
  }
  return 1;
}
// random doubles
static unsigned long long rngstate;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline double urand(){return (xr()>>11)*(1.0/9007199254740992.0);}
static inline int irand(int n){return (int)(xr()%(unsigned long long)n);}

int main(int argc,char**argv){
  const char*seedfn=argv[1];
  const char*outfn=argv[2];
  int cycles=atoi(argv[3]);
  int iters=atoi(argv[4]);
  double T0=atof(argv[5]), T1=atof(argv[6]);
  rngstate=argc>7?strtoull(argv[7],0,10):88172645463325252ULL;
  load(seedfn);
  int best[N][N]; long long besttot=total;
  memcpy(best,L,sizeof L);
  fprintf(stderr,"start %lld\n",total);
  int cols[8]; int oldv[2][8]; int perm[8];
  for(int cyc=0;cyc<cycles;cyc++){
    double T=T0*pow(T1/T0,(double)cyc/(cycles>1?cycles-1:1));
    for(int it=0;it<iters;it++){
      int r1=irand(N), r2=irand(N);
      int k;
      int t=irand(10);
      if(t<2){ // one-row move
        r2=r1;
        k=2+irand(3);
      } else if(t<7) k=2;
      else if(t<9) k=3;
      else k=4;
      // pick k distinct columns
      for(int i=0;i<k;i++){
        int c; int dup;
        do{ c=irand(N); dup=0; for(int j=0;j<i;j++) if(cols[j]==c){dup=1;break;} }while(dup);
        cols[i]=c;
      }
      // random permutation of pairs
      for(int i=0;i<k;i++)perm[i]=i;
      for(int i=k-1;i>0;i--){int j=irand(i+1); int tmp=perm[i];perm[i]=perm[j];perm[j]=tmp;}
      int rr2 = (r1==r2)? -1 : r2;
      // save old
      for(int i=0;i<k;i++){ oldv[0][i]=L[r1][cols[i]]; if(rr2>=0) oldv[1][i]=L[rr2][cols[i]]; }
      // apply: pair at column cols[i] moves to column cols[perm[i]]
      for(int i=0;i<k;i++){ L[r1][cols[perm[i]]]=oldv[0][i]; if(rr2>=0) L[rr2][cols[perm[i]]]=oldv[1][i]; }
      if(!valid_cols(cols,k)){
        // restore
        for(int i=0;i<k;i++){ L[r1][cols[i]]=oldv[0][i]; if(rr2>=0) L[rr2][cols[i]]=oldv[1][i]; }
        continue;
      }
      // update pos for affected rows
      setpos_row(r1); if(rr2>=0) setpos_row(rr2);
      // compute delta
      long long oldsum=0,newsum=0; int nv[64], nr[64]; int cnt=0;
      for(int s=0;s<N;s++){
        if(s==r1) continue;
        oldsum+=pc[r1][s]; int v=count_pair(r1,s); nv[cnt]=v; nr[cnt]=s; cnt++;
      }
      if(rr2>=0){
        for(int s=0;s<N;s++){
          if(s==rr2||s==r1) continue;
          oldsum+=pc[rr2][s]; int v=count_pair(rr2,s); nv[cnt]=v; nr[cnt]=s; cnt++;
        }
        oldsum+=pc[r1][rr2]; int v=count_pair(r1,rr2); nv[cnt]=v; nr[cnt]=rr2; cnt++;
      }
      for(int i=0;i<cnt;i++) newsum+=nv[i];
      long long ntot=total-oldsum+newsum;
      int accept = (ntot>=total);
      if(!accept){
        double d=(double)(ntot-total);
        if(urand()<exp(d/T)) accept=1;
      }
      if(accept){
        for(int s=0;s<N;s++){ if(s==r1)continue; int v=count_pair(r1,s); pc[r1][s]=pc[s][r1]=v; }
        if(rr2>=0){ for(int s=0;s<N;s++){ if(s==rr2)continue; int v=count_pair(rr2,s); pc[rr2][s]=pc[s][rr2]=v; } }
        total=ntot;
        if(total>besttot){ besttot=total; memcpy(best,L,sizeof L); save(outfn); fprintf(stderr,"cyc %d it %d total %lld\n",cyc,it,total); }
      } else {
        // undo
        for(int i=0;i<k;i++){ L[r1][cols[i]]=oldv[0][i]; if(rr2>=0) L[rr2][cols[i]]=oldv[1][i]; }
        setpos_row(r1); if(rr2>=0) setpos_row(rr2);
      }
    }
  }
  save(outfn);
  fprintf(stderr,"final best %lld\n",besttot);
  printf("%lld\n",besttot);
  return 0;
}
