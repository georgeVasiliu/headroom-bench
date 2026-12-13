#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 64
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];   /* pos[r][s] = col of symbol s in row r */
static int rp[MAXN][MAXN];    /* rp[s][c] = row of symbol s in col c */
static int Tf[MAXN][MAXN];
static long long S;

static void build_aux(void){
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){pos[r][L[r][c]]=c;rp[L[r][c]][c]=r;}
}
static int compute_t(int a,int b){
  int cnt=0;
  for(int c=0;c<n;c++){
    int c2=pos[a][L[b][c]];
    if(c2>c && pos[a][L[b][c2]]==c)cnt++;
  }
  return cnt;
}
static void recompute_all(void){
  S=0;
  for(int a=0;a<n;a++){Tf[a][a]=0;for(int b=a+1;b<n;b++){int t=compute_t(a,b);Tf[a][b]=Tf[b][a]=t;S+=t;}}
}
static long long count_all(void){
  long long s=0; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)s+=compute_t(a,b); return s;
}

static int read_sq(const char*path){
  FILE*f=fopen(path,"r"); if(!f){fprintf(stderr,"no file %s\n",path);return 0;}
  n=0; int rows=0;
  char line[4096];
  while(fgets(line,sizeof line,f)){
    int vals[MAXN],k=0; char*p=line;
    while(*p && k<MAXN){ while(*p==' '||*p=='\t'||*p=='\n'||*p=='\r')p++; if(!*p)break;
      vals[k++]=strtol(p,&p,10);}
    if(k>0){ if(n==0)n=k; if(k!=n){fprintf(stderr,"bad row len\n");return 0;} for(int i=0;i<n;i++)L[rows][i]=vals[i]; rows++; }
  }
  fclose(f);
  if(rows!=n){fprintf(stderr,"rows %d != n %d\n",rows,n);return 0;}
  return 1;
}
static void write_sq(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<n;r++){for(int c=0;c<n;c++){fprintf(f,"%d%c",L[r][c], c==n-1?'\n':' ');}}
  fclose(f);
}
static void print_sq(void){
  for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf("%2d ",L[r][c]);printf("\n");}
}

/* ---------- group builders ---------- */
static int gmul(int type,int x,int y){
  /* returns element index of product */
  if(type==0){ /* cyclic Z_n */
    return (x+y)%n;
  } else if(type==1){ /* dihedral D_{2m}: elements (i,e), i in Z_m, e in {0,1} */
    int m=n/2; int i=x%m, e=x/m, j=y%m, f=y/m;
    int jj = e? ((m-j)%m) : j;
    return ((i+jj)%m) + m*((e+f)%2);
  } else if(type==2){ /* Z_2^2 x Z_m : index = i*4+u  (m=n/4) */
    int m=n/4; int u=x%4, i=x/4, v=y%4, j=y/4;
    return (((i+j)%m)*4 + (u^v));
  } else if(type==3){ /* AGL(1,5): (a,b) a in {1,2,3,4}, b in Z_5 ; index = (a-1)*5+b */
    int a=x/5+1,b=x%5, c=y/5+1,d=y%5;
    int aa=(a*c)%5; int bb=(a*d+b)%5; return (aa-1)*5+bb;
  } else if(type==4){ /* dicyclic Dic_5 order 20 : a^i (i in Z_10), a^i x ; index = i + 10*e */
    int m=n/2; int i=x%m,e=x/m,j=y%m,f=y/m;
    int jj = e? ((m-j)%m): j;
    return ((i+jj)%m) + m*((e+f)%2);
  } else if(type==5){ /* Z_2 x Z_10 : index = i + 10*e, i in Z_10, e in Z_2 */
    int m=n/2; int i=x%m,e=x/m,j=y%m,f=y/m;
    return ((i+j)%m) + m*((e+f)%2);
  }
  return -1;
}
static void build_group(int type){
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=gmul(type,i,j);
  build_aux();
}

/* inflation: L[(i,a)][(j,b)] = k*M[i][j] + A[a][b] */
static void inflate(const char*pathM,int k,const char*out,int inner){
  int M[MAXN][MAXN]; int m;
  FILE*f=fopen(pathM,"r"); int rows=0; char line[4096];
  while(fgets(line,sizeof line,f)){int vals[MAXN],kk=0;char*p=line;
    while(*p&&kk<MAXN){while(*p==' '||*p=='\t'||*p=='\n'||*p=='\r')p++;if(!*p)break;vals[kk++]=strtol(p,&p,10);}
    if(kk>0){for(int i=0;i<kk;i++)M[rows][i]=vals[i];rows++;}}
  fclose(f); m=rows;
  n=m*k;
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)for(int a=0;a<k;a++)for(int b=0;b<k;b++){
    int av;
    if(inner==0){ av=(a+b)%k; }            /* cyclic */
    else { /* Z_2^t xor (k power of 2) */
      av=a^b;
    }
    L[i*k+a][j*k+b]=k*M[i][j]+av;
  }
  build_aux(); write_sq(out);
  printf("inflated to n=%d score=%lld\n",n,count_all());
}

/* ---------- SA ---------- */
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static long long sa(long long moves,double T0,double T1,int seed,int verbose){
  rngstate = (unsigned long long)seed*0x9E3779B97F4A7C15ULL + 12345ULL;
  long long best=S; static int bestL[MAXN][MAXN];
  memcpy(bestL,L,sizeof(int)*MAXN*MAXN);
  double decay = (T1>0 && T0>0)? pow(T1/T0, 1.0/(double)moves) : 1.0;
  double T=T0;
  int olda[MAXN], oldb[MAXN];
  int inM[MAXN];
  for(long long it=0; it<moves; it++){
    T*=decay;
    int type = ((rnd()%100)<80)?0:1;
    if(type==0){
      int a=(int)(rnd()%n), b=(int)(rnd()%n);
      if(a==b) continue;
      if(a>b){int t=a;a=b;b=t;}
      int sig[MAXN];
      for(int c=0;c<n;c++) sig[c]=pos[a][L[b][c]];
      int seen[MAXN]; memset(seen,0,sizeof(int)*n);
      int cand[MAXN], nc=0;
      for(int c=0;c<n;c++) if(!seen[c]){
        int x=c, len=0;
        while(!seen[x]){seen[x]=1;len++;x=sig[x];}
        if(len>=3) cand[nc++]=c;
      }
      if(nc==0) continue;
      int start=cand[rnd()%nc];
      /* gather cycle */
      int cyc[MAXN], cl=0; int x=start;
      do { cyc[cl++]=x; x=sig[x]; } while(x!=start);
      for(int i=0;i<n;i++){olda[i]=Tf[a][i];oldb[i]=Tf[b][i];}
      for(int i=0;i<cl;i++){int c=cyc[i]; int t=L[a][c];L[a][c]=L[b][c];L[b][c]=t;}
      for(int i=0;i<cl;i++){int c=cyc[i]; pos[a][L[a][c]]=c; pos[b][L[b][c]]=c; rp[L[a][c]][c]=a; rp[L[b][c]][c]=b;}
      long long oldsum=0,newsum=0;
      for(int i=0;i<n;i++) if(i!=a) oldsum+=olda[i];
      for(int i=0;i<n;i++) if(i!=b) oldsum+=oldb[i];
      oldsum-=olda[b];
      for(int i=0;i<n;i++) if(i!=a){int t=compute_t(a,i);Tf[a][i]=Tf[i][a]=t;newsum+=t;}
      for(int i=0;i<n;i++) if(i!=b){int t=compute_t(b,i);Tf[b][i]=Tf[i][b]=t;newsum+=t;}
      newsum-=Tf[a][b];
      long long delta=newsum-oldsum;
      int acc = (delta>=0);
      if(!acc){ if(T>1e-9 && rnd01() < exp((double)delta/T)) acc=1; }
      if(acc){ S+=delta; if(S>best){best=S;memcpy(bestL,L,sizeof(int)*MAXN*MAXN);} }
      else {
        for(int i=0;i<cl;i++){int c=cyc[i]; int t=L[a][c];L[a][c]=L[b][c];L[b][c]=t;}
        for(int i=0;i<cl;i++){int c=cyc[i]; pos[a][L[a][c]]=c; pos[b][L[b][c]]=c; rp[L[a][c]][c]=a; rp[L[b][c]][c]=b;}
        for(int i=0;i<n;i++){Tf[a][i]=Tf[i][a]=olda[i]; Tf[b][i]=Tf[i][b]=oldb[i];}
      }
    } else {
      int c1=(int)(rnd()%n), c2=(int)(rnd()%n);
      if(c1==c2) continue;
      if(c1>c2){int t=c1;c1=c2;c2=t;}
      int tau[MAXN];
      for(int r=0;r<n;r++) tau[r]=rp[L[r][c1]][c2];
      int seen[MAXN]; memset(seen,0,sizeof(int)*n);
      int cand[MAXN], nc=0;
      for(int r=0;r<n;r++) if(!seen[r]){
        int x=r,len=0; while(!seen[x]){seen[x]=1;len++;x=tau[x];}
        if(len>=3) cand[nc++]=r;
      }
      if(nc==0) continue;
      int start=cand[rnd()%nc];
      int cyc[MAXN], cl=0; int x=start;
      do{cyc[cl++]=x;x=tau[x];}while(x!=start);
      /* save */
      static int sav[MAXN][MAXN];
      long long oldsum=0;
      memset(inM,0,sizeof(int)*n);
      for(int i=0;i<cl;i++) inM[cyc[i]]=1;
      for(int r=0;r<n;r++)for(int q=r+1;q<n;q++) if(inM[r]||inM[q]) oldsum+=Tf[r][q];
      for(int i=0;i<cl;i++) sav[i][0]=L[cyc[i]][c1], sav[i][1]=L[cyc[i]][c2];
      for(int i=0;i<cl;i++){int t=L[cyc[i]][c1];L[cyc[i]][c1]=L[cyc[i]][c2];L[cyc[i]][c2]=t;}
      for(int i=0;i<cl;i++){int r=cyc[i]; pos[r][L[r][c1]]=c1;pos[r][L[r][c2]]=c2; rp[L[r][c1]][c1]=r; rp[L[r][c2]][c2]=r;}
      long long newsum=0;
      for(int r=0;r<n;r++)for(int q=r+1;q<n;q++) if(inM[r]||inM[q]){int t=compute_t(r,q);Tf[r][q]=Tf[q][r]=t;newsum+=t;}
      long long delta=newsum-oldsum;
      int acc=(delta>=0);
      if(!acc){ if(T>1e-9 && rnd01()<exp((double)delta/T)) acc=1; }
      if(acc){ S+=delta; if(S>best){best=S;memcpy(bestL,L,sizeof(int)*MAXN*MAXN);} }
      else {
        for(int i=0;i<cl;i++){int t=L[cyc[i]][c1];L[cyc[i]][c1]=L[cyc[i]][c2];L[cyc[i]][c2]=t;}
        for(int i=0;i<cl;i++){int r=cyc[i]; pos[r][L[r][c1]]=c1;pos[r][L[r][c2]]=c2; rp[L[r][c1]][c1]=r; rp[L[r][c2]][c2]=r;}
        for(int r=0;r<n;r++)for(int q=r+1;q<n;q++) if(inM[r]||inM[q]){int t=compute_t(r,q);Tf[r][q]=Tf[q][r]=t;}
      }
    }
  }
  memcpy(L,bestL,sizeof(int)*MAXN*MAXN);
  build_aux(); recompute_all();
  if(verbose) printf("sa done best=%lld final=%lld\n",best,S);
  return best;
}

/* random latin square by row-wise backtracking */
static int rnd_latin(int nloc){
  int used[MAXN];
  for(int r=0;r<nloc;r++){
    int colused[MAXN]; memset(colused,0,sizeof(int)*nloc);
    for(int c=0;c<nloc;c++) colused[c]=-1;
    /* column used sets */
    static int colsym[MAXN][MAXN];
    for(int c=0;c<nloc;c++)for(int s=0;s<nloc;s++)colsym[c][s]=0;
    for(int r2=0;r2<r;r2++)for(int c=0;c<nloc;c++)colsym[c][L[r2][c]]=1;
    int perm[MAXN]; for(int i=0;i<nloc;i++)perm[i]=i;
    for(int i=nloc-1;i>0;i--){int j=(int)(rnd()%(i+1));int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    /* try perm, fix conflicts by backtracking */
    static int chosen[MAXN]; static int usedsym[MAXN];
    memset(usedsym,0,sizeof(int)*nloc);
    int ok=1;
    /* simple backtracking */
    int idx=0; int stack[MAXN]; 
    for(int i=0;i<nloc;i++) stack[i]=0;
    idx=0;
    while(idx>=0 && idx<nloc){
      int found=0;
      while(stack[idx]<nloc){
        int s=perm[stack[idx]]; stack[idx]++;
        if(!usedsym[s] && !colsym[idx][s]){ chosen[idx]=s; usedsym[s]=1; found=1; break; }
      }
      if(found){ idx++; if(idx<nloc) stack[idx]=0; }
      else { if(idx==0){ok=0;break;} usedsym[chosen[idx-1]]=0; idx--; }
    }
    if(!ok) return 0;
    for(int c=0;c<nloc;c++) L[r][c]=chosen[c];
  }
  build_aux();
  return 1;
}

/* exhaustive enumeration for small n */
static long long emax; static int eL[MAXN][MAXN]; static int cnt_sq;
static void enum_rows(int r,int nn,int colsym[MAXN][MAXN],int perm[MAXN],int idx,int usedsym[MAXN],int chosen[MAXN]);

int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage\n");return 1;}
  const char*cmd=argv[1];
  if(!strcmp(cmd,"count")){
    if(!read_sq(argv[2]))return 1;
    build_aux(); printf("n=%d score=%lld\n",n,count_all()); return 0;
  } else if(!strcmp(cmd,"show")){
    if(!read_sq(argv[2]))return 1; build_aux(); print_sq(); printf("score=%lld\n",count_all()); return 0;
  } else if(!strcmp(cmd,"group")){
    n=atoi(argv[2]); int type=atoi(argv[3]); build_group(type);
    write_sq(argv[4]); printf("n=%d type=%d score=%lld\n",n,type,count_all()); return 0;
  } else if(!strcmp(cmd,"inflate")){
    int k=atoi(argv[3]); int inner=atoi(argv[5]);
    inflate(argv[2],k,argv[4],inner); return 0;
  } else if(!strcmp(cmd,"sa")){
    if(!read_sq(argv[2]))return 1; build_aux(); recompute_all();
    long long moves=atoll(argv[4]); double T0=atof(argv[5]), T1=atof(argv[6]); int seed=atoi(argv[7]);
    printf("start score=%lld\n",S);
    long long b=sa(moves,T0,T1,seed,1);
    write_sq(argv[3]); printf("best=%lld written %s\n",b,argv[3]);
    printf("recount=%lld\n",count_all());
    return 0;
  } else if(!strcmp(cmd,"rand")){
    n=atoi(argv[2]); rngstate=(unsigned long long)atoi(argv[3])*0x9E3779B97F4A7C15ULL+7;
    if(!rnd_latin(n)){printf("failed\n");return 1;}
    write_sq(argv[4]); printf("score=%lld\n",count_all()); return 0;
  }
  return 0;
}
