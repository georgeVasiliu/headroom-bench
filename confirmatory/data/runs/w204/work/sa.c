#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];   /* pos[r][s]=col of symbol s in row r */
static int pc[MAXN][MAXN];    /* pc[i][j] i<j */
static unsigned rs;
static inline unsigned rnd(void){ rs = rs*1664525u + 1013904223u; return rs>>8; }

static inline int paircount(int r1,int r2){
  const int *A=L[r1]; const int *P=pos[r2]; int cnt=0;
  for(int c=0;c<n;c++){ int p=P[A[c]]; if(p>c && P[A[p]]==c) cnt++; }
  return cnt;
}
static inline int getpc(int a,int b){ return a<b?pc[a][b]:pc[b][a]; }
static void recompute_all(void){ for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) pc[i][j]=paircount(i,j); }
static int total(void){ int s=0; for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) s+=pc[i][j]; return s; }

static void write_sol(const char*fn,int sc){
  char tmp[256]; snprintf(tmp,sizeof tmp,"%s.tmp",fn);
  FILE*f=fopen(tmp,"w"); if(!f) return;
  for(int i=0;i<n;i++){ for(int j=0;j<n;j++){ if(j) fputc(' ',f); fprintf(f,"%d",L[i][j]); } fputc('\n',f);} 
  fclose(f); rename(tmp,fn);
  FILE*g=fopen("best_score.txt","w"); if(g){fprintf(g,"%d\n",sc);fclose(g);} 
}

/* init types */
static void init_cyclic(void){ for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(i+j)%n; }
static void init_dihedral(void){ /* n even: (a,e)*(b,d)=(a+(-1)^e b, e+d) a in Z_{n/2} */
  int m=n/2;
  for(int a=0;a<m;a++)for(int e=0;e<2;e++){ int r=2*a+e;
    for(int b=0;b<m;b++)for(int d=0;d<2;d++){ int c=2*b+d;
      int aa=(a+((e==0)?b:((m-b)%m)))%m; L[r][c]=2*aa+((e+d)&1);
    }}
}
static void init_rand(int kind){
  /* kind 1: random isotopy of cyclic: L[i][j]=(A[i]+B[j])%n ; kind 2: random via many trades */
  if(kind==1){ int A[MAXN],B[MAXN]; for(int i=0;i<n;i++){A[i]=i;B[i]=i;}
    for(int i=n-1;i>0;i--){int j=rnd()%(i+1);int t=A[i];A[i]=A[j];A[j]=t;t=B[i];B[i]=B[j];B[j]=t;}
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(A[i]+B[j])%n; }
  else { init_cyclic(); for(int i=0;i<n;i++)for(int j=0;j<n;j++){} }
}
static void load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);} 
  for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read fail\n");exit(1);} 
  fclose(f);
}
static void setpos(void){ for(int i=0;i<n;i++)for(int j=0;j<n;j++)pos[i][L[i][j]]=j; }

int main(int argc,char**argv){
  /* args: n seed mode time_sec init outfile [initfile] [algo] [LH] */
  n=atoi(argv[1]); rs=(unsigned)atoi(argv[2])*2654435761u+12345u;
  int mode=atoi(argv[3]); double tlim=atof(argv[4]); int init=atoi(argv[5]);
  const char*out=argv[6];
  const char*infile = (argc>7)?argv[7]:"";
  int algo = (argc>8)?atoi(argv[8]):0;
  int LH = (argc>9)?atoi(argv[9]):4000;
  if(init==0) init_cyclic(); else if(init==1) init_dihedral(); else if(init==2) init_rand(1);
  else if(init==3) load(infile);
  setpos();
  if(init==2){ /* randomize by trades */
    recompute_all();
    for(int it=0;it<400000;it++){
      int r1=rnd()%n,r2=rnd()%n,c1=rnd()%n,c2=rnd()%n;
      if(r1==r2||c1==c2) continue;
      int a=L[r1][c1],b=L[r1][c2],c=L[r2][c1],d=L[r2][c2];
      L[r1][c1]=d;L[r1][c2]=c;L[r2][c1]=b;L[r2][c2]=a;
      pos[r1][d]=c1;pos[r1][c]=c2;pos[r2][b]=c1;pos[r2][a]=c2;
    }
  }
  recompute_all();
  int cur=total(), best=cur;
  if(best>0) write_sol(out,best);
  static long hist[200000]; for(int i=0;i<LH;i++) hist[i]=cur;
  int idx=0; int newp1[MAXN],newp2[MAXN];
  clock_t t0=clock();
  double T=atof(getenv("T0")?getenv("T0"):"2.0");
  double Tend=atof(getenv("TEND")?getenv("TEND"):"0.15");
  long iters=0;
  long maxit = (mode==3)? atol(getenv("MAXIT")?getenv("MAXIT"):"100000000") : 0;
  double cool=(mode==0)? pow(Tend/T,1.0/(double)(atol(getenv("COOLIT")?getenv("COOLIT"):"4000000"))) : 1.0;
  while(1){
    if(((iters&1023)==0)){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    iters++;
    int r1=rnd()%n,r2=rnd()%n,c1=rnd()%n,c2=rnd()%n;
    if(r1==r2||c1==c2) continue;
    int oldsum=0;
    for(int x=0;x<n;x++){ if(x!=r1) oldsum+=getpc(r1,x); if(x!=r2) oldsum+=getpc(r2,x); }
    oldsum-=getpc(r1,r2);
    int a=L[r1][c1],b=L[r1][c2],c=L[r2][c1],d=L[r2][c2];
    L[r1][c1]=d;L[r1][c2]=c;L[r2][c1]=b;L[r2][c2]=a;
    pos[r1][d]=c1;pos[r1][c]=c2;pos[r2][b]=c1;pos[r2][a]=c2;
    int newsum=0;
    for(int x=0;x<n;x++){ if(x!=r1){int v=paircount(r1,x);newp1[x]=v;newsum+=v;} if(x!=r2){int v=paircount(r2,x);newp2[x]=v;newsum+=v;} }
    newsum-=paircount(r1,r2);
    int delta=newsum-oldsum;
    int accept=0;
    if(mode==0){ /* SA */
      if(delta>=0) accept=1;
      else if(T>0.01 && (double)(rnd()%1000000)/1000000.0 < exp((double)delta/T)) accept=1;
    } else { /* LAHC */
      int cand=cur+delta;
      if(cand>=cur || cand>=hist[idx]) accept=1;
    }
    if(accept){
      for(int x=0;x<n;x++){ if(x!=r1){ if(x<r1) pc[x][r1]=newp1[x]; else pc[r1][x]=newp1[x]; } }
      for(int x=0;x<n;x++){ if(x!=r2){ if(x<r2) pc[x][r2]=newp2[x]; else pc[r2][x]=newp2[x]; } }
      cur+=delta;
      if(cur>best){ best=cur; write_sol(out,best); }
    } else {
      L[r1][c1]=a;L[r1][c2]=b;L[r2][c1]=c;L[r2][c2]=d;
      pos[r1][a]=c1;pos[r1][b]=c2;pos[r2][c]=c1;pos[r2][d]=c2;
    }
    if(mode==0) T*=cool;
    else { if(cur>hist[idx]) hist[idx]=cur; idx++; if(idx>=LH) idx=0; }
    if(mode==3 && iters>maxit) break;
  }
  printf("n=%d init=%d algo=%d best=%d iters=%ld\n",n,init,algo,best,iters);
  fflush(stdout);
  return 0;
}
