#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 32
static int N;
static int L[MAXN][MAXN], cnt[MAXN][MAXN], bestL[MAXN][MAXN];
static int total, besttot;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double rndd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int count_pair(int r1,int r2){
  int pos[MAXN];
  for(int c=0;c<N;c++) pos[L[r1][c]]=c;
  int k=0;
  for(int c=0;c<N;c++){ int c2=pos[L[r2][c]]; if(c2>c && pos[L[r2][c2]]==c) k++; }
  return k;
}
static int full_count(void){
  int t=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) t+=count_pair(a,b); return t;
}
static void full_recount(void){
  total=0;
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++){ int k=count_pair(a,b); cnt[a][b]=cnt[b][a]=k; total+=k; }
}
static void read_square(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no file %s\n",fn);exit(1);}
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read err %s\n",fn);exit(1);}
  fclose(f);
}
static void write_square(const char*fn,int M[MAXN][MAXN]){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j)fputc(' ',f); fprintf(f,"%d",M[i][j]); } fputc('\n',f); }
  fclose(f);
}

/* ---------- exhaustive enumeration (small N) ---------- */
static int enumN=5;
static int ru[8][8], cu[8][8];
static long nsol=0; static int emax=0; static int eb[8][8]; static int nbest=0; static char bestfns[400][64];
static int enum_count(void){
  int t=0;
  for(int a=0;a<enumN;a++) for(int b=a+1;b<enumN;b++){
    int pos[8]; for(int c=0;c<enumN;c++) pos[L[a][c]]=c;
    for(int c=0;c<enumN;c++){ int c2=pos[L[b][c]]; if(c2>c && pos[L[b][c2]]==c) t++; }
  }
  return t;
}
static void rec(int pos){
  if(pos==enumN*enumN){
    nsol++;
    int v=enum_count();
    if(v>emax){ emax=v; nbest=0; memcpy(eb,L,sizeof(eb)); }
    if(v==emax && nbest<400){ memcpy(eb,L,sizeof(eb));
      /* store best square too */ }
    return;
  }
  int r=pos/enumN,c=pos%enumN;
  for(int s=0;s<enumN;s++) if(!ru[r][s]&&!cu[c][s]){ ru[r][s]=cu[c][s]=1; L[r][c]=s; rec(pos+1); ru[r][s]=cu[c][s]=0; }
}

/* ---------- doubling construction: L[(x,a)][(y,b)] = (M[x][y], a (+) b) ---------- */
/* inner op given by table op[4][4] */
static void doubling(int m,int h,int op[4][4],int M[MAXN][MAXN],int out[MAXN][MAXN]){
  int n=m*h;
  for(int x=0;x<m;x++) for(int a=0;a<h;a++){
    int r=x*h+a;
    for(int y=0;y<m;y++) for(int b=0;b<h;b++){
      int c=y*h+b;
      out[r][c]=M[x][y]*h+op[a][b];
    }
  }
}

/* ---------- SA ---------- */
static int oldcnt[MAXN][MAXN];
static int sa_run(double T0,double T1,long iters,const char*out){
  full_recount();
  besttot=total; memcpy(bestL,L,sizeof(L));
  double T=T0;
  double cool=(iters>1)?pow(T1/T0,1.0/(double)iters):1.0;
  int aff[2*MAXN], oa[2*MAXN], na;
  for(long it=0; it<iters; it++){
    T*=cool;
    if(0){ }
    int type=rnd(10);
    if(type<6){
      int r1=rnd(N), r2=rnd(N); if(r1==r2) continue;
      int pos[MAXN], q[MAXN];
      for(int c=0;c<N;c++) pos[L[r1][c]]=c;
      for(int c=0;c<N;c++) q[L[r1][c]]=L[r2][c];
      int seen[MAXN]; memset(seen,0,sizeof(seen));
      int cs[MAXN], cl[MAXN], nc=0;
      for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
      if(!nc) continue;
      int ci=rnd(nc), s0=cs[ci], len=cl[ci];
      int cols[MAXN]; int t=s0; for(int i=0;i<len;i++){ cols[i]=pos[t]; t=q[t]; }
      na=0;
      for(int x=0;x<N;x++) if(x!=r1){ aff[na]=r1*MAXN+x; oa[na]=cnt[r1][x]; na++; }
      for(int x=0;x<N;x++) if(x!=r2){ aff[na]=r2*MAXN+x; oa[na]=cnt[r2][x]; na++; }
      for(int i=0;i<len;i++){ int c=cols[i]; int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
      int delta=0;
      for(int i=0;i<na;i++){ int code=aff[i]; int a=code/MAXN, b=code%MAXN; int k=count_pair(a,b); cnt[a][b]=cnt[b][a]=k; delta+=k-oa[i]; }
      if(delta>=0 || rndd()<exp((double)delta/T)){
        total+=delta;
        if(total>besttot){ besttot=total; memcpy(bestL,L,sizeof(L)); }
      } else {
        for(int i=0;i<len;i++){ int c=cols[i]; int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
        for(int i=0;i<na;i++){ int code=aff[i]; int a=code/MAXN,b=code%MAXN; cnt[a][b]=cnt[b][a]=oa[i]; }
      }
    } else if(type<8){
      /* column move */
      int c1=rnd(N), c2=rnd(N); if(c1==c2) continue;
      int pos[MAXN], q[MAXN];
      for(int r=0;r<N;r++) pos[L[r][c1]]=r;
      for(int r=0;r<N;r++) q[L[r][c1]]=L[r][c2];
      int seen[MAXN]; memset(seen,0,sizeof(seen));
      int cs[MAXN], cl[MAXN], nc=0;
      for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
      if(!nc) continue;
      int ci=rnd(nc), s0=cs[ci], len=cl[ci];
      int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){ rows[i]=pos[t]; t=q[t]; }
      int ot=total; memcpy(oldcnt,cnt,sizeof(cnt));
      for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
      full_recount();
      int delta=total-ot;
      if(delta>=0 || rndd()<exp((double)delta/T)){
        if(total>besttot){ besttot=total; memcpy(bestL,L,sizeof(L)); }
      } else {
        for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
        memcpy(cnt,oldcnt,sizeof(cnt)); total=ot;
      }
    } else {
      /* symbol move: swap L[r][x],L[r][y] over a cycle of rows */
      int x=rnd(N), y=rnd(N); if(x==y) continue;
      int rowof[MAXN], q[MAXN];
      for(int r=0;r<N;r++) rowof[L[r][x]]=r;
      for(int r=0;r<N;r++) q[r]=rowof[L[r][y]];
      int seen[MAXN]; memset(seen,0,sizeof(seen));
      int cs[MAXN], cl[MAXN], nc=0;
      for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
      if(!nc) continue;
      int ci=rnd(nc), s0=cs[ci], len=cl[ci];
      int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){ rows[i]=t; t=q[t]; }
      int ot=total; memcpy(oldcnt,cnt,sizeof(cnt));
      for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][x]; L[r][x]=L[r][y]; L[r][y]=tmp; }
      full_recount();
      int delta=total-ot;
      if(delta>=0 || rndd()<exp((double)delta/T)){
        if(total>besttot){ besttot=total; memcpy(bestL,L,sizeof(L)); }
      } else {
        for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][x]; L[r][x]=L[r][y]; L[r][y]=tmp; }
        memcpy(cnt,oldcnt,sizeof(cnt)); total=ot;
      }
    }
  }
  write_square(out,bestL);
  memcpy(L,bestL,sizeof(L));
  printf("best %d verify %d\n",besttot,full_count());
  return besttot;
}

int main(int argc,char**argv){
  if(argc<2){ fprintf(stderr,"usage\n"); return 1; }
  if(!strcmp(argv[1],"enum")){
    enumN=atoi(argv[2]); N=enumN;
    rec(0);
    printf("nsol %ld emax %d\n",nsol,emax);
    N=enumN;
    for(int i=0;i<enumN;i++){ for(int j=0;j<enumN;j++) printf("%d ",eb[i][j]); printf("\n"); }
    return 0;
  }
  if(!strcmp(argv[1],"count")){
    N=atoi(argv[2]); read_square(argv[3]);
    printf("count %d\n",full_count());
    return 0;
  }
  if(!strcmp(argv[1],"double")){
    /* double m h inner in out   inner: 0=Z_2,1=Z_4,2=V_4 */
    int m=atoi(argv[2]), h=atoi(argv[3]), inn=atoi(argv[4]);
    int op[4][4]; memset(op,0,sizeof(op));
    if(h==2){ op[0][0]=0;op[0][1]=1;op[1][0]=1;op[1][1]=0; }
    else if(h==4){
      if(inn==1){ for(int a=0;a<4;a++) for(int b=0;b<4;b++) op[a][b]=(a+b)%4; }
      else { for(int a=0;a<4;a++) for(int b=0;b<4;b++) op[a][b]=a^b; }
    }
    N=m; read_square(argv[5]);
    int M[MAXN][MAXN]; memcpy(M,L,sizeof(M));
    N=m*h;
    int out[MAXN][MAXN]; doubling(m,h,op,M,out);
    memcpy(L,out,sizeof(L));
    printf("double count %d\n",full_count());
    write_square(argv[6],L);
    return 0;
  }
  if(!strcmp(argv[1],"sa")){
    /* sa N iters T0 T1 seed start out */
    N=atoi(argv[2]); long iters=atol(argv[3]); double T0=atof(argv[4]), T1=atof(argv[5]);
    rs=(unsigned long long)atoll(argv[6])*2654435761ULL+12345ULL;
    if(strcmp(argv[7],"-")) read_square(argv[7]);
    printf("start %d\n",full_count());
    sa_run(T0,T1,iters,argv[8]);
    return 0;
  }

  if(!strcmp(argv[1],"walk")){
    /* walk N steps seed in out */
    N=atoi(argv[2]); long steps=atol(argv[3]);
    rs=(unsigned long long)atoll(argv[4])*2654435761ULL+999ULL;
    read_square(argv[5]);
    full_recount();
    for(long it=0; it<steps; it++){
      int type=rnd(3);
      if(type==0){
        int r1=rnd(N), r2=rnd(N); if(r1==r2) continue;
        int pos[MAXN], q[MAXN];
        for(int c=0;c<N;c++) pos[L[r1][c]]=c;
        for(int c=0;c<N;c++) q[L[r1][c]]=L[r2][c];
        int seen[MAXN]; memset(seen,0,sizeof(seen));
        int cs[MAXN], cl[MAXN], nc=0;
        for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
        if(!nc) continue;
        int ci=rnd(nc), s0=cs[ci], len=cl[ci];
        int cols[MAXN]; int t=s0; for(int i=0;i<len;i++){ cols[i]=pos[t]; t=q[t]; }
        for(int i=0;i<len;i++){ int c=cols[i]; int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
      } else if(type==1){
        int c1=rnd(N), c2=rnd(N); if(c1==c2) continue;
        int pos[MAXN], q[MAXN];
        for(int r=0;r<N;r++) pos[L[r][c1]]=r;
        for(int r=0;r<N;r++) q[L[r][c1]]=L[r][c2];
        int seen[MAXN]; memset(seen,0,sizeof(seen));
        int cs[MAXN], cl[MAXN], nc=0;
        for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
        if(!nc) continue;
        int ci=rnd(nc), s0=cs[ci], len=cl[ci];
        int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){ rows[i]=pos[t]; t=q[t]; }
        for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
      } else {
        int x=rnd(N), y=rnd(N); if(x==y) continue;
        int rowof[MAXN], q[MAXN];
        for(int r=0;r<N;r++) rowof[L[r][x]]=r;
        for(int r=0;r<N;r++) q[r]=rowof[L[r][y]];
        int seen[MAXN]; memset(seen,0,sizeof(seen));
        int cs[MAXN], cl[MAXN], nc=0;
        for(int s=0;s<N;s++) if(!seen[s]){ int t=s,len=0; while(!seen[t]){ seen[t]=1; t=q[t]; len++; } if(len>1){ cs[nc]=s; cl[nc]=len; nc++; } }
        if(!nc) continue;
        int ci=rnd(nc), s0=cs[ci], len=cl[ci];
        int rows[MAXN]; int t=s0; for(int i=0;i<len;i++){ rows[i]=t; t=q[t]; }
        for(int i=0;i<len;i++){ int r=rows[i]; int tmp=L[r][x]; L[r][x]=L[r][y]; L[r][y]=tmp; }
      }
    }
    full_recount();
    printf("walk count %d\n",total);
    write_square(argv[6],L);
    return 0;
  }
  fprintf(stderr,"bad mode\n"); return 1;
}
