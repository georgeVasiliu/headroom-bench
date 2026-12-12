#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N];
static int pos[N][N];      // pos[r][s] = column of symbol s in row r
static int posc[N][N];     // posc[c][s] = row of symbol s in col c
static int cnt[N][N];
static long long total;
static int best[N][N]; static long long bestscore=-1;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%n);}

static int paircnt(int r1,int r2){
  int c=0; int*p1=pos[r1]; int*L2=L[r2];
  for(int s=0;s<N;s++){int t=L2[p1[s]]; if(t!=s&&L2[p1[t]]==s)c++;}
  return c>>1;
}
static void fullcount(){
  total=0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)cnt[i][j]=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int v=paircnt(i,j);cnt[i][j]=v;total+=v;}
}
static void rebuildpos(){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){pos[r][L[r][c]]=c;posc[c][L[r][c]]=r;}
}
// recompute all pairs involving at least one row in changed[] (marked)
static void update(int*changed,int nch){
  static int mark[N];
  for(int i=0;i<N;i++)mark[i]=0;
  for(int i=0;i<nch;i++)mark[changed[i]]=1;
  for(int i=0;i<nch;i++){
    int r=changed[i];
    for(int j=0;j<N;j++){ if(j==r)continue;
      int a=r<j?r:j,b=r<j?j:r;
      int nv=paircnt(a,b);
      total+= nv-cnt[a][b]; cnt[a][b]=nv;
    }
  }
}
// direction 0=rows 1=cols 2=symbols
static int doMove(int dir){
  static int cyc[N]; static int perm[N]; static int changed[N]; int nch=0;
  int a=rnd(N),b=rnd(N); if(a==b)b=(b+1)%N;
  int k=0;
  if(dir==0){
    int*p1=pos[a]; int*Lb=L[b];
    for(int s=0;s<N;s++)perm[s]=Lb[p1[s]];
    // find cycles
    int vis[N]; for(int i=0;i<N;i++)vis[i]=0;
    int start=rnd(N);
    for(int t=0;t<N;t++){int s=(start+t)%N; if(vis[s])continue; if(perm[perm[s]]==s&&perm[s]!=s){ /*2cycle*/ }
      // collect cycle
      int cy[N],cl=0,x=s; while(!vis[x]){vis[x]=1;cy[cl++]=x;x=perm[x];}
      if(cl>=2&&rnd(3)==0){ // pick this cycle
        for(int i=0;i<cl;i++){int sy=cy[i];int c=pos[a][sy];L[a][c]=perm[sy];L[b][c]=sy;}
        changed[0]=a;changed[1]=b;nch=2; k=cl; goto done;
      }
    }
    // fallback: pick first cycle of len>=2
    {int s=start; int cy[N],cl=0,x=s; while(1){cy[cl++]=x;x=perm[x]; if(x==s)break;}
     for(int i=0;i<cl;i++){int sy=cy[i];int c=pos[a][sy];L[a][c]=perm[sy];L[b][c]=sy;}
     changed[0]=a;changed[1]=b;nch=2;k=cl;}
    goto done;
  } else if(dir==1){
    // column flip: analogous using columns as "rows"
    int *pc1=posc[a], *Cc=NULL;
    // sigma_c(x)=row of symbol x in column c  => posc[c][x]
    for(int s=0;s<N;s++){ int r2=posc[b][s]; perm[s]=r2; } // perm(x)=posc[b][x]? need composition
    // relative perm on symbols: x -> posc[b][ posc[a][x] ... ] careful: rows are symbols; mapping symbol x to symbol at same row
    // sigma_c(x) = row r with L[r][c]=x  = posc[c][x]
    // pi(x) = sigma_b^{-1}( sigma_a(x) ) : sigma_a(x)=r=posc[a][x]; sigma_b^{-1}(r) = L[r][b]
    for(int x=0;x<N;x++){ int r=posc[a][x]; perm[x]=L[r][b]; }
    int vis[N]; for(int i=0;i<N;i++)vis[i]=0;
    int start=rnd(N);
    for(int t=0;t<N;t++){int s=(start+t)%N; if(vis[s])continue;
      int cy[N],cl=0,x=s; while(!vis[x]){vis[x]=1;cy[cl++]=x;x=perm[x];}
      if(cl>=2&&rnd(2)==0){
        for(int i=0;i<cl;i++){int sy=cy[i];int r=posc[a][sy];L[r][a]=perm[sy];L[r][b]=sy;}
        changed[0]=r; // will fill below
        // gather changed rows
        nch=0; for(int i=0;i<cl;i++){int sy=cy[i];changed[nch++]=posc[a][sy];}
        k=cl; goto done;
      }
    }
    {int s=start;int cy[N],cl=0,x=s;while(1){cy[cl++]=x;x=perm[x];if(x==s)break;}
     nch=0; for(int i=0;i<cl;i++){int sy=cy[i];int r=posc[a][sy];L[r][a]=perm[sy];L[r][b]=sy;changed[nch++]=r;}
     k=cl;}
    goto done;
  } else {
    // symbol flip: symbols a,b
    // rho(r) = posc[pos[r][a]][b]
    int vis[N]; for(int i=0;i<N;i++)vis[i]=0;
    int start=rnd(N);
    for(int t=0;t<N;t++){int s=(start+t)%N; if(vis[s])continue;
      int cy[N],cl=0,x=s; while(!vis[x]){vis[x]=1;cy[cl++]=x;x=posc[pos[x][a]][b];}
      if(cl>=2&&rnd(2)==0){
        nch=0;
        for(int i=0;i<cl;i++){int r=cy[i];int c1=pos[r][a],c2=pos[r][b];L[r][c1]=b;L[r][c2]=a;changed[nch++]=r;}
        k=cl; goto done;
      }
    }
    {int s=start;int cy[N],cl=0,x=s;while(1){cy[cl++]=x;x=posc[pos[x][a]][b];if(x==s)break;}
     nch=0;for(int i=0;i<cl;i++){int r=cy[i];int c1=pos[r][a],c2=pos[r][b];L[r][c1]=b;L[r][c2]=a;changed[nch++]=r;}
     k=cl;}
    goto done;
  }
done:
  rebuildpos();
  update(changed,nch);
  return k;
}
static void readfile(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){printf("nofile\n");exit(1);} 
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1){printf("bad\n");exit(1);} fclose(f);
}
int main(int argc,char**argv){
  rs ^= (unsigned long long)time(NULL)*2654435761ULL;
  if(argc>1) readfile(argv[1]);
  else { for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N; }
  rebuildpos(); fullcount();
  printf("start %lld\n",total);
  bestscore=total; memcpy(best,L,sizeof L);
  long long iters = argc>2? atoll(argv[2]) : 20000000LL;
  double T0 = argc>3? atof(argv[3]) : 1.2, T1= argc>4? atof(argv[4]):0.02;
  double T=T0;
  long long acc=0;
  for(long long it=0; it<iters; it++){
    if((it&1023)==0){ T = T0*pow(T1/T0,(double)it/(double)iters); }
    int dir=rnd(3);
    int old=L[0][0];
    // snapshot affected: store full copy of L is 1600 bytes -> too slow? do cheap: save rows changed
    static int save[N][N]; 
    int changedrows[N],nch=0;
    // We'll just copy whole L (1600 ints) - acceptable? 20*20=400 ints=1600B; 20M iters*1600B = too slow. 
    // instead: do move, compute delta, if reject we must undo. Simplest: remember we can invert by repeating? Instead store the cycle.
    // Simple approach: copy L into save (400 ints) - 400 ops per iter is fine relative to update cost (~760).
    memcpy(save,L,sizeof L);
    long long oldtotal=total;
    doMove(dir);
    double d = (double)(total-oldtotal);
    int accept = d>=0 || (xr()%1000000ULL) < (unsigned long long)(1000000.0*exp(d/T));
    if(accept){ acc++; if(total>bestscore){bestscore=total; memcpy(best,L,sizeof L); printf("new best %lld at %lld\n",bestscore,it); fflush(stdout);
        FILE*f=fopen("/work/best.txt","w"); for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d ",L[i][j]);fprintf(f,"\n");} fclose(f);} }
    else { memcpy(L,save,sizeof L); total=oldtotal; rebuildpos();
      // restore cnt? cnt was modified in update -> need restore. Instead recompute cnt fully (expensive) OR recompute cnt for changed pairs.
      // For correctness: recompute all cnt for pairs touching the (now-restored) rows is expensive. Simpler: fullcount() (190 paircnts).
      fullcount();
    }
    (void)old;(void)changedrows;(void)nch;
  }
  printf("final best %lld acc %lld\n",bestscore,acc);
  return 0;
}
