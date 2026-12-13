#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 40
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];
static int cnt[MAXN][MAXN];

static int paircnt(int r1,int r2){
  int c,c2,t=0;
  for(c=0;c<n;c++){
    c2=pos[r2][L[r1][c]];
    if(c2>c && pos[r2][L[r1][c2]]==c) t++;
  }
  return t;
}
static void rebuild(void){
  int r,c,a,b;
  for(r=0;r<n;r++)for(c=0;c<n;c++) pos[r][L[r][c]]=c;
  for(a=0;a<n;a++)for(b=a+1;b<n;b++){ cnt[a][b]=paircnt(a,b); }
}
static int total(void){ int s=0,a,b; for(a=0;a<n;a++)for(b=a+1;b<n;b++) s+=cnt[a][b]; return s; }

/* ---------- enumeration of reduced latin squares ---------- */
static int bestI; static int bestL[MAXN][MAXN];
static unsigned int rowmask[MAXN], colmask[MAXN];
static long long leaves;

static void dfs(int r,int c){
  int s;
  if(r==n){
    rebuild(); int t=total(); leaves++;
    if(t>bestI){ bestI=t; memcpy(bestL,L,sizeof(L)); }
    return;
  }
  if(c==n){ dfs(r+1,1); return; }
  for(s=0;s<n;s++){
    if(!((rowmask[r]>>s)&1) && !((colmask[c]>>s)&1)){
      L[r][c]=s; rowmask[r]|=1u<<s; colmask[c]|=1u<<s;
      dfs(r,c+1);
      rowmask[r]&=~(1u<<s); colmask[c]&=~(1u<<s);
    }
  }
}
static void enumerate(void){
  int r,c;
  memset(L,0,sizeof(L));
  for(c=0;c<n;c++) L[0][c]=c;
  for(r=0;r<n;r++) L[r][0]=r;
  for(r=0;r<n;r++) rowmask[r]=0;
  for(c=0;c<n;c++) colmask[c]=0;
  rowmask[0]=(n==32)?0xffffffffu:((1u<<n)-1);
  for(c=0;c<n;c++) colmask[c]|=1u<<c;   /* L[0][c]=c */
  for(r=1;r<n;r++) rowmask[r]|=1u<<r;
  colmask[0]=(n==32)?0xffffffffu:((1u<<n)-1);
  bestI=-1; leaves=0;
  dfs(1,1);
  printf("n=%d reducedmax=%d leaves=%lld\n",n,bestI,leaves);
  for(r=0;r<n;r++){for(c=0;c<n;c++)printf("%d ",bestL[r][c]);printf("\n");}
}

/* ---------- rng ---------- */
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%m); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int bestGlobal; static int bestGL[MAXN][MAXN];

static int readfile(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return 0; int r,c;
  for(r=0;r<n;r++)for(c=0;c<n;c++){ if(fscanf(f,"%d",&L[r][c])!=1){fclose(f);return 0;} }
  fclose(f); return 1;
}
static void writefile(const char*fn){
  FILE*f=fopen(fn,"w"); int r,c;
  for(r=0;r<n;r++){ for(c=0;c<n;c++){ fprintf(f,"%d",L[r][c]); if(c<n-1)fprintf(f," "); } fprintf(f,"\n"); }
  fclose(f);
}
static void writefileL(const char*fn,int A[MAXN][MAXN]){
  FILE*f=fopen(fn,"w"); int r,c;
  for(r=0;r<n;r++){ for(c=0;c<n;c++){ fprintf(f,"%d",A[r][c]); if(c<n-1)fprintf(f," "); } fprintf(f,"\n"); }
  fclose(f);
}

/* random latin square by row-wise backtracking */
static int fillrow(int r){
  int c,s; static int perm[MAXN];
  if(r==n) return 1;
  /* try random permutation consistent with columns */
  int tried[MAXN]; int ok;
  /* simple randomized backtracking */
  int used[MAXN]; for(s=0;s<n;s++) used[s]=0;
  for(c=0;c<n;c++){
    int avail[MAXN],na=0;
    for(s=0;s<n;s++) if(!used[s]){ int bad=0; for(int rr=0;rr<r;rr++) if(L[rr][c]==s){bad=1;break;} if(!bad) avail[na++]=s; }
    if(na==0) return 0;
    s=avail[rndi(na)];
    L[r][c]=s; used[s]=1;
    if(!fillrow(r+1)) { /* retry: give up */ return 0; }
    return 1;
  }
  return 1;
}

int main(int argc,char**argv){
  if(argc<2){printf("usage\n");return 1;}
  if(!strcmp(argv[1],"enum")){ n=atoi(argv[2]); enumerate(); return 0; }
  if(!strcmp(argv[1],"count")){ n=atoi(argv[2]); if(!readfile(argv[3])){printf("readerr\n");return 1;} rebuild(); printf("SCORE %d\n",total()); return 0; }
  if(!strcmp(argv[1],"sa")){
    n=atoi(argv[2]); long long iters=atoll(argv[3]); rs=strtoull(argv[4],0,10);
    double T0=atof(argv[5]), T1=atof(argv[6]);
    const char*init=argv[7]; const char*out=argv[8];
    if(!strcmp(init,"rand")){
      /* random latin square via cyclic + random row/col/sym perms */
      int r,c;
      for(r=0;r<n;r++)for(c=0;c<n;c++) L[r][c]=(r+c)%n;
      int pr[MAXN],pc[MAXN],ps[MAXN];
      for(r=0;r<n;r++)pr[r]=r; for(c=0;c<n;c++)pc[c]=c;
      for(r=n-1;r>0;r--){int j=rndi(r+1);int t=pr[r];pr[r]=pr[j];pr[j]=t;}
      for(c=n-1;c>0;c--){int j=rndi(c+1);int t=pc[c];pc[c]=pc[j];pc[j]=t;}
      int tmp[MAXN][MAXN];
      for(r=0;r<n;r++)for(c=0;c<n;c++) tmp[r][c]=L[pr[r]][pc[c]];
      /* random symbol perm */
      {int pp[MAXN];for(c=0;c<n;c++)pp[c]=c;for(c=n-1;c>0;c--){int j=rndi(c+1);int t=pp[c];pp[c]=pp[j];pp[j]=t;} for(r=0;r<n;r++)for(c=0;c<n;c++) L[r][c]=pp[tmp[r][c]];}
      /* extra random trades to decorrelate */
      for(int it=0;it<2000;it++){
        int r1=rndi(n),r2=rndi(n); if(r1==r2)continue;
        for(c=0;c<n;c++) pos[r2][L[r2][c]]=c;
        int p[MAXN]; for(c=0;c<n;c++) p[c]=pos[r2][L[r1][c]];
        int cc=rndi(n); if(p[cc]==cc) continue;
        int cyc[MAXN],k=0,x=cc; do{cyc[k++]=x;x=p[x];}while(x!=cc&&k<n);
        if(k<2)continue;
        for(int i=0;i<k;i++){int t=L[r1][cyc[i]];L[r1][cyc[i]]=L[r2][cyc[i]];L[r2][cyc[i]]=t;}
      }
    } else {
      if(!readfile(init)){printf("init readerr\n");return 1;}
    }
    rebuild(); int cur=total(); bestGlobal=cur; memcpy(bestGL,L,sizeof(L));
    long long acc=0;
    for(long long it=0; it<iters; it++){
      double T=T0*pow(T1/T0,(double)it/(double)iters);
      int mv = (rndi(100)<80)?0:1;
      if(mv==0){
        int r1=rndi(n),r2=rndi(n); if(r1==r2){continue;}
        int c,c2;
        for(c=0;c<n;c++) pos[r2][L[r2][c]]=c;
        int p[MAXN]; for(c=0;c<n;c++) p[c]=pos[r2][L[r1][c]];
        int cc=rndi(n); if(p[cc]==cc) continue;
        int cyc[MAXN],k=0,x=cc; do{cyc[k++]=x;x=p[x];}while(x!=cc&&k<n);
        if(k<2) continue;
        /* old contributions */
        int oldv=0,newv=0;
        int oth[MAXN],no=0;
        for(int z=0;z<n;z++) if(z!=r1&&z!=r2) oth[no++]=z;
        int oc1[MAXN],oc2[MAXN],ocr;
        for(int i=0;i<no;i++){ oc1[i]=cnt[r1<oth[i]?r1:oth[i]][r1<oth[i]?oth[i]:r1]; oc2[i]=cnt[r2<oth[i]?r2:oth[i]][r2<oth[i]?oth[i]:r2]; }
        ocr=cnt[r1<r2?r1:r2][r1<r2?r2:r1];
        for(int i=0;i<k;i++){int t=L[r1][cyc[i]];L[r1][cyc[i]]=L[r2][cyc[i]];L[r2][cyc[i]]=t;}
        for(c=0;c<n;c++){ pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c; }
        int nc1[MAXN],nc2[MAXN],ncr;
        for(int i=0;i<no;i++){ nc1[i]=paircnt(r1,oth[i]); nc2[i]=paircnt(r2,oth[i]); }
        ncr=paircnt(r1,r2);
        int delta=0;
        for(int i=0;i<no;i++) delta+= (nc1[i]-oc1[i])+(nc2[i]-oc2[i]);
        delta += ncr-ocr;
        if(delta>=0 || rndd() < exp(delta/T)){
          cur+=delta;
          for(int i=0;i<no;i++){ cnt[r1<oth[i]?r1:oth[i]][r1<oth[i]?oth[i]:r1]=nc1[i]; cnt[r2<oth[i]?r2:oth[i]][r2<oth[i]?oth[i]:r2]=nc2[i]; }
          cnt[r1<r2?r1:r2][r1<r2?r2:r1]=ncr;
          if(cur>bestGlobal){ bestGlobal=cur; memcpy(bestGL,L,sizeof(L)); writefileL(out,bestGL); }
        } else {
          for(int i=0;i<k;i++){int t=L[r1][cyc[i]];L[r1][cyc[i]]=L[r2][cyc[i]];L[r2][cyc[i]]=t;}
          for(c=0;c<n;c++){ pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c; }
        }
      } else {
        int c1=rndi(n),c2=rndi(n); if(c1==c2) continue;
        int r;
        for(r=0;r<n;r++){ int s; for(s=0;s<n;s++) if(L[r][s]==L[0][0]){} }
        /* build q[r] = row in col c2 holding symbol L[r][c1] */
        int q[MAXN]; int cc2[MAXN];
        for(r=0;r<n;r++) cc2[L[r][c2]]=r;
        for(r=0;r<n;r++) q[r]=cc2[L[r][c1]];
        int r0=rndi(n); if(q[r0]==r0) continue;
        int cyc[MAXN],k=0,x=r0; do{cyc[k++]=x;x=q[x];}while(x!=r0&&k<n);
        if(k<2) continue;
        int oldI=cur;
        for(int i=0;i<k;i++){int t=L[cyc[i]][c1];L[cyc[i]][c1]=L[cyc[i]][c2];L[cyc[i]][c2]=t;}
        rebuild(); int newI=total();
        int delta=newI-oldI;
        if(delta>=0 || rndd()<exp(delta/T)){
          cur=newI; if(cur>bestGlobal){bestGlobal=cur;memcpy(bestGL,L,sizeof(L));writefileL(out,bestGL);}
        } else {
          for(int i=0;i<k;i++){int t=L[cyc[i]][c1];L[cyc[i]][c1]=L[cyc[i]][c2];L[cyc[i]][c2]=t;}
          rebuild();
        }
      }
      if((it&0xfffff)==0){ /* progress */ }
    }
    rebuild();
    printf("best=%d cur=%d\n",bestGlobal,total());
    return 0;
  }
  if(!strcmp(argv[1],"dump")){ n=atoi(argv[2]); readfile(argv[3]); rebuild(); printf("%d\n",total()); return 0; }
  printf("unknown mode\n"); return 1;
}
