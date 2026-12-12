#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N];
static int pos[N][N];
static int best[N][N];
static int bestScore = -1;
static int cur;
static unsigned long long rs = 88172645463325252ULL;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static int score(void){
  int tot=0;
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) pos[r][L[r][c]]=c;
  for(int r1=0;r1<N;r1++){
    const int*p1=L[r1];
    for(int r2=r1+1;r2<N;r2++){
      const int*p2=L[r2]; const int*pos2=pos[r2];
      int cnt=0;
      for(int c=0;c<N;c++){
        int d=pos2[p1[c]];
        if(d!=c && pos2[p1[d]]==c) cnt++;
      }
      tot+=cnt>>1;
    }
  }
  return tot;
}

static void saveBest(void){
  FILE*f=fopen("best.txt","w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++) fprintf(f,"%d%s",best[r][c], c==N-1?"":" "); fprintf(f,"\n");}
  fclose(f);
}

static void considerBest(void){
  if(cur>bestScore){
    bestScore=cur;
    memcpy(best,L,sizeof(L));
    saveBest();
    printf("best %d\n",bestScore); fflush(stdout);
  }
}

static void transpose(void){
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){int t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;}
}

static void doSwap(int r1,int r2,int*cols,int k){
  for(int i=0;i<k;i++){int c=cols[i]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;}
}

/* one random move; returns 0 if no move generated */
static int randMove(int *cols){
  int r1=ri(N), r2=ri(N);
  if(r1==r2) return 0;
  if(r1>r2){int t=r1;r1=r2;r2=t;}
  static int sig[N];
  const int*p1=L[r1]; const int*pos2=pos[r2];
  for(int c=0;c<N;c++) sig[c]=pos2[p1[c]];
  int c0=ri(N);
  int k=0; int c=c0;
  do { cols[k++]=c; c=sig[c]; } while(c!=c0 && k<N);
  /* maybe add more cycles */
  if(ri(100)<35){
    /* pick random unvisited column */
    static int vis[N];
    memset(vis,0,sizeof(vis));
    for(int i=0;i<k;i++) vis[cols[i]]=1;
    int tries=0, c1=-1;
    while(tries<10){int x=ri(N); if(!vis[x]){c1=x;break;} tries++;}
    if(c1>=0){
      int c=c1;
      do { if(k<N) cols[k++]=c; vis[c]=1; c=sig[c]; } while(c!=c1 && k<N);
    }
  }
  doSwap(r1,r2,cols,k);
  return 1;
}

static void randMoveT(int *cols){ /* column version */
  transpose();
  randMove(cols);
  transpose();
}

int main(int argc,char**argv){
  rs ^= (unsigned long long)time(NULL)*2654435761ULL;
  const char*seedfile = (argc>1)?argv[1]:NULL;
  double T0 = (argc>2)?atof(argv[2]):2.0;
  double T1 = (argc>3)?atof(argv[3]):0.02;
  long iters = (argc>4)?atol(argv[4]):2000000L;
  if(seedfile){
    FILE*f=fopen(seedfile,"r");
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"read err\n");return 1;}
    fclose(f);
  } else {
    /* D_10 group table */
    for(int x=0;x<N;x++) for(int y=0;y<N;y++){
      int a=x/2,b=x%2,c=y/2,d=y%2;
      int cc = b? ((10-c)%10): c;
      L[x][y] = ((a+cc)%10)*2 + ((b+d)%2);
    }
  }
  cur=score(); memcpy(best,L,sizeof(L)); bestScore=cur; saveBest();
  printf("start %d\n",cur); fflush(stdout);
  int cols[N];
  double T=T0;
  double decay = pow(T1/T0, 1.0/(double)iters);
  for(long it=0; it<iters; it++){
    int saveL[2][N]; int which=-1;
    /* save state of the two rows for undo: easier to save whole square rows affected */
    static int oldL[N][N];
    memcpy(oldL,L,sizeof(L));
    int isT = (ri(100)<50);
    int ok;
    if(isT){ transpose(); ok=randMove(cols); transpose(); }
    else ok=randMove(cols);
    if(!ok) continue;
    int ns=score();
    int d=ns-cur;
    if(d>=0 || rd()<exp((double)d/T)){
      cur=ns; considerBest();
    } else {
      memcpy(L,oldL,sizeof(L));
    }
    T*=decay;
    if(it<8){ printf("it %ld cur %d ns %d best %d T %.3f isT %d ok %d\n",it,cur,ns,bestScore,T,isT,ok); fflush(stdout);}
  }
  printf("final best %d\n",bestScore);
  saveBest();
  return 0;
}
