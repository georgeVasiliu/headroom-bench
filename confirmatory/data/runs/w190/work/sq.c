#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 26
static int N;
static int L[MAXN][MAXN];
static int colpos[MAXN][MAXN];
static int rowpos[MAXN][MAXN];
static int pc[MAXN][MAXN];
static long total;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrnd(void){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate;
}
static inline int rndint(int n){ return (int)(xrnd()%(unsigned long long)n); }

static int pair_count(int r1,int r2){
  int cnt=0; int p[MAXN];
  for(int s=0;s<N;s++) p[s]=L[r1][colpos[r2][s]];
  for(int s=0;s<N;s++){int t=p[s]; if(t>s && p[t]==s) cnt++;}
  return cnt;
}

static void rebuild(void){
  for(int r=0;r<N;r++){ for(int s=0;s<N;s++) colpos[r][s]=-1;
    for(int c=0;c<N;c++) colpos[r][L[r][c]]=c; }
  for(int c=0;c<N;c++){ for(int s=0;s<N;s++) rowpos[c][s]=-1;
    for(int r=0;r<N;r++) rowpos[c][L[r][c]]=r; }
  total=0;
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++){int v=pair_count(a,b);pc[a][b]=v;pc[b][a]=v;total+=v;}
}

static void fix_row(int r){
  for(int o=0;o<N;o++){ if(o==r) continue;
    int v=pair_count(r<o?r:o, r<o?o:r);
    total += v - pc[r][o];
    pc[r][o]=v; pc[o][r]=v;
  }
}

static void read_square(const char *fn){
  FILE *f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);}
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"read error\n");exit(1);}
  fclose(f);
}
static void write_square(const char *fn){
  FILE *f=fopen(fn,"w"); if(!f){fprintf(stderr,"cannot write %s\n",fn);exit(1);}
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ if(c) fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f);}
  fclose(f);
}

/* ---------------- order 5 enumeration ---------------- */
static int E5[5][5]; static int best5; static int best5sq[5][5];
static int used5[5][5];
static void dfs5(int r){
  if(r==5){
    int cnt=0;
    for(int a=0;a<5;a++) for(int b=a+1;b<5;b++)
      for(int c1=0;c1<5;c1++) for(int c2=c1+1;c2<5;c2++)
        if(E5[a][c1]==E5[b][c2] && E5[a][c2]==E5[b][c1]) cnt++;
    if(cnt>best5){best5=cnt;memcpy(best5sq,E5,sizeof(E5));}
    return;
  }
  int a[5]; for(int i=0;i<5;i++)a[i]=i;
  for(;;){
    if(a[0]==r){
      int ok=1;
      for(int c=0;c<5;c++){ if(used5[c][a[c]]){ok=0;break;} }
      if(ok){
        for(int c=0;c<5;c++){ E5[r][c]=a[c]; used5[c][a[c]]=1; }
        dfs5(r+1);
        for(int c=0;c<5;c++) used5[c][a[c]]=0;
      }
    }
    int i=3; while(i>=0 && a[i]>a[i+1]) i--;
    if(i<0) break;
    int j=4; while(a[j]<a[i]) j--;
    int t=a[i];a[i]=a[j];a[j]=t;
    for(int l=i+1,rr=4;l<rr;l++,rr--){t=a[l];a[l]=a[rr];a[rr]=t;}
  }
}

/* ---------------- trades ---------------- */
static int apply_row_trade(int r1,int r2){
  int p[MAXN]; for(int s=0;s<N;s++) p[s]=L[r1][colpos[r2][s]];
  int seen[MAXN]; for(int s=0;s<N;s++) seen[s]=0;
  int starts[MAXN],lens[MAXN],nc=0;
  for(int s=0;s<N;s++) if(!seen[s]){
    int len=0,x=s; while(!seen[x]){seen[x]=1;x=p[x];len++;}
    if(len>=3){starts[nc]=s;lens[nc]=len;nc++;}
  }
  if(nc==0) return 0;
  int pick=rndint(nc);
  int cyc[MAXN],x=starts[pick],k=lens[pick];
  for(int t=0;t<k;t++){cyc[t]=x;x=p[x];}
  int cols[MAXN];
  for(int t=0;t<k;t++) cols[t]=colpos[r1][cyc[t]];
  for(int t=0;t<k;t++){ int c=cols[t]; int s1=L[r1][c],s2=L[r2][c]; L[r1][c]=s2;L[r2][c]=s1; }
  return 1;
}
static int apply_col_trade(int c1,int c2){
  int p[MAXN]; for(int s=0;s<N;s++) p[s]=L[rowpos[c2][s]][c1];
  int seen[MAXN]; for(int s=0;s<N;s++) seen[s]=0;
  int starts[MAXN],lens[MAXN],nc=0;
  for(int s=0;s<N;s++) if(!seen[s]){
    int len=0,x=s; while(!seen[x]){seen[x]=1;x=p[x];len++;}
    if(len>=3){starts[nc]=s;lens[nc]=len;nc++;}
  }
  if(nc==0) return 0;
  int pick=rndint(nc);
  int cyc[MAXN],x=starts[pick],k=lens[pick];
  for(int t=0;t<k;t++){cyc[t]=x;x=p[x];}
  int rws[MAXN];
  for(int t=0;t<k;t++) rws[t]=rowpos[c1][cyc[t]];
  for(int t=0;t<k;t++){ int r=rws[t]; int s1=L[r][c1],s2=L[r][c2]; L[r][c1]=s2;L[r][c2]=s1; }
  return 1;
}

static int ils_main(int,char**);
static int fixrows_of_row(int r){
  for(int s=0;s<N;s++) colpos[r][s]=-1;
  for(int c=0;c<N;c++){ colpos[r][L[r][c]]=c; rowpos[c][L[r][c]]=r; }
  return 0;
}


static int ils_main(int argc,char**argv){
  N=atoi(argv[2]); long iters=atol(argv[3]);
  rngstate=(unsigned long long)atoll(argv[4])*2654435761ULL+12345ULL;
  read_square(argv[5]); rebuild();
  int best=(int)total; write_square(argv[6]);
  long limit=atol(argv[7]); int pert=atoi(argv[8]); int tol=atoi(argv[9]);
  long noimp=0; static int s1[2][MAXN];
  for(long it=0;it<iters;it++){
    long old=total;
    int r1=rndint(N),r2=rndint(N); while(r2==r1) r2=rndint(N);
    int iscol=(xrnd()&7)==0;
    if(!iscol){
      memcpy(s1[0],L[r1],sizeof(L[0])); memcpy(s1[1],L[r2],sizeof(L[0]));
      if(!apply_row_trade(r1,r2)){ noimp++; continue; }
      fixrows_of_row(r1); fixrows_of_row(r2); fix_row(r1); fix_row(r2);
      if(total>=old-tol){ if(total>old) noimp=0; else noimp++; }
      else { memcpy(L[r1],s1[0],sizeof(L[0])); memcpy(L[r2],s1[1],sizeof(L[0]));
             fixrows_of_row(r1); fixrows_of_row(r2); fix_row(r1); fix_row(r2); noimp++; }
    } else {
      int c1=rndint(N),c2=rndint(N); while(c2==c1) c2=rndint(N);
      for(int r=0;r<N;r++){ s1[0][r]=L[r][c1]; s1[1][r]=L[r][c2]; }
      if(!apply_col_trade(c1,c2)){ noimp++; continue; }
      rebuild();
      if(total>=old-tol){ if(total>old) noimp=0; else noimp++; }
      else { for(int r=0;r<N;r++){ L[r][c1]=s1[0][r]; L[r][c2]=s1[1][r]; } rebuild(); noimp++; }
    }
    if(total>best){ best=(int)total; write_square(argv[6]); fprintf(stderr,"it=%ld best %d\n",it,best); }
    if(noimp>limit){
      noimp=0;
      for(int k=0;k<pert;k++){ int a=rndint(N),b=rndint(N); while(b==a)b=rndint(N);
        if(apply_row_trade(a,b)){ fixrows_of_row(a); fixrows_of_row(b); fix_row(a); fix_row(b); } }
      if(total>best){ best=(int)total; write_square(argv[6]); fprintf(stderr,"pert best %d\n",best); }
    }
  }
  rebuild(); printf("final %ld best %d\n",total,best); return 0;
}

int main(int argc,char**argv){
  if(argc<2) return 1;
  if(!strcmp(argv[1],"ils")) return ils_main(argc,argv);
  if(!strcmp(argv[1],"f5")){
    memset(used5,0,sizeof(used5));
    for(int c=0;c<5;c++){E5[0][c]=c;used5[c][c]=1;}
    best5=-1; dfs5(1);
    printf("max intercalates order 5 = %d\n",best5);
    for(int r=0;r<5;r++){for(int c=0;c<5;c++)printf("%d ",best5sq[r][c]);printf("\n");}
    return 0;
  }
  if(!strcmp(argv[1],"lift")){
    int m=atoi(argv[2]),h=atoi(argv[3]);
    N=m*h;
    int Q[MAXN][MAXN];
    FILE*f=fopen(argv[4],"r"); if(!f)return 1;
    for(int i=0;i<m;i++)for(int j=0;j<m;j++) if(fscanf(f,"%d",&Q[i][j])!=1){fprintf(stderr,"err\n");return 1;}
    fclose(f);
    for(int i=0;i<m;i++)for(int a=0;a<h;a++)for(int j=0;j<m;j++)for(int b=0;b<h;b++)
      L[i*h+a][j*h+b]=Q[i][j]*h+((a^b)&(h-1));
    write_square(argv[5]);
    rebuild(); printf("lifted square intercalates = %ld\n",total);
    return 0;
  }
  if(!strcmp(argv[1],"count")){
    N=atoi(argv[2]); read_square(argv[3]); rebuild(); printf("SCORE %ld\n",total); return 0;
  }
  if(!strcmp(argv[1],"sa")){
    N=atoi(argv[2]); long iters=atol(argv[3]); rngstate=(unsigned long long)atoll(argv[4])*2654435761ULL+12345ULL;
    if(strcmp(argv[5],"-")) read_square(argv[5]);
    else { for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(r+c)%N; }
    rebuild();
    double T0=atof(argv[7]),T1=atof(argv[8]);
    int best=(int)total; write_square(argv[6]);
    double T=T0, decay=pow(T1/T0,1.0/(double)iters);
    long acc=0;
    static int s1[2][MAXN];
    for(long it=0; it<iters; it++){
      long old=total;
      int r1=rndint(N),r2=rndint(N); while(r2==r1) r2=rndint(N);
      int iscol = (xrnd()&3)==0;
      if(!iscol){
        memcpy(s1[0],L[r1],sizeof(L[0])); memcpy(s1[1],L[r2],sizeof(L[0]));
        if(!apply_row_trade(r1,r2)){ T*=decay; continue; }
        fixrows_of_row(r1); fixrows_of_row(r2);
        fix_row(r1); fix_row(r2);
        if(!(total>=old || (T>1e-9 && (double)(xrnd()%1000000)/1000000.0 < exp((double)(total-old)/T)))){
          memcpy(L[r1],s1[0],sizeof(L[0])); memcpy(L[r2],s1[1],sizeof(L[0]));
          fixrows_of_row(r1); fixrows_of_row(r2);
          fix_row(r1); fix_row(r2);
          if(total!=old){fprintf(stderr,"MISMATCH %ld %ld\n",total,old);return 1;}
        } else acc++;
      } else {
        int c1=rndint(N),c2=rndint(N); while(c2==c1) c2=rndint(N);
        for(int r=0;r<N;r++){ s1[0][r]=L[r][c1]; s1[1][r]=L[r][c2]; }
        if(!apply_col_trade(c1,c2)){ T*=decay; continue; }
        rebuild();
        if(!(total>=old || (T>1e-9 && (double)(xrnd()%1000000)/1000000.0 < exp((double)(total-old)/T)))){
          for(int r=0;r<N;r++){ L[r][c1]=s1[0][r]; L[r][c2]=s1[1][r]; }
          rebuild();
          if(total!=old){fprintf(stderr,"MISMATCH2 %ld %ld\n",total,old);return 1;}
        } else acc++;
      }
      if(total>best){ best=(int)total; write_square(argv[6]); fprintf(stderr,"it=%ld new best %d\n",it,best); }
      T*=decay;
    }
    rebuild();
    printf("final %ld best %d accepted %ld\n",total,best,acc);
    return 0;
  }
  fprintf(stderr,"unknown mode\n"); return 1;
}
