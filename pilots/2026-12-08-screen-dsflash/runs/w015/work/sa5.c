#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define R 31
#define K 16
#define NTRIP 560
#define NV 27

static int tripOf[K][K][K];
static unsigned char M[R][K];
static unsigned char cnt[NTRIP][NV];
static unsigned char prod[R][K][3];
static const int mulv[3][3] = {{0,0,0},{9,3,1},{18,6,2}};
typedef struct { int trip, o1, o2, mc, m1, m2; } TI;
static TI info[K][105];
static int freemask[K];
static int freecols[K], nfree;
static int tot; static int pc[K][K][3][3]; static int D; static double LAM;
static unsigned char bestM[R][K];
static int bestTot;

static unsigned long long rngstate;
static inline unsigned long long rnd64(void){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate;
}
static inline double rnd01(void){ return (double)(rnd64()>>11) * (1.0/9007199254740992.0); }

static int computeTot(void){
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int seen[27]; memset(seen,0,sizeof(seen));
    for(int r=0;r<R;r++) seen[9*M[r][i]+3*M[r][j]+M[r][l]]=1;
    for(int q=0;q<27;q++) t+=seen[q];
  }
  return t;
}

static void setup(void){
  int idx=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++) tripOf[i][j][l]=idx++;
  for(int c=0;c<K;c++){
    int n=0;
    for(int a=0;a<K;a++)for(int b=a+1;b<K;b++){
      if(a==c||b==c) continue;
      int cols[3]; cols[0]=a; cols[1]=b; cols[2]=c;
      for(int x=0;x<3;x++)for(int y=x+1;y<3;y++) if(cols[y]<cols[x]){int tmp=cols[x];cols[x]=cols[y];cols[y]=tmp;}
      info[c][n].trip = tripOf[cols[0]][cols[1]][cols[2]];
      info[c][n].o1=a; info[c][n].o2=b;
      for(int x=0;x<3;x++){
        if(cols[x]==c) info[c][n].mc=x;
        else if(cols[x]==a) info[c][n].m1=x;
        else info[c][n].m2=x;
      }
      n++;
    }
  }
}

static void rebuild(void){
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)for(int i=0;i<3;i++) prod[r][c][i]=(unsigned char)mulv[M[r][c]][i];
  memset(cnt,0,sizeof(cnt)); memset(pc,0,sizeof(pc));
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int tr=tripOf[i][j][l];
    for(int r=0;r<R;r++) cnt[tr][9*M[r][i]+3*M[r][j]+M[r][l]]++;
  }
  tot=computeTot();
  for(int r=0;r<R;r++)for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)pc[i][j][M[r][i]][M[r][j]]++;
  D=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int a=0;a<3;a++)for(int b=0;b<3;b++) D += (pc[i][j][a][b]<3?3-pc[i][j][a][b]:0);
}

static void writeOutMat(const char* path, unsigned char* mat){
  FILE*f=fopen(path,"w");
  for(int r=0;r<R;r++){ for(int c=0;c<K;c++){ fputc('0'+mat[r*K+c],f); if(c<K-1) fputc(' ',f);} fputc('\n',f);}
  fclose(f);
}
static void loadMat(const char* path, unsigned char* mat){
  FILE*f=fopen(path,"r");
  for(int r=0;r<R;r++)for(int c=0;c<K;c++){ int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"read err\n");exit(1);} mat[r*K+c]=(unsigned char)v; }
  fclose(f);
}

int main(int argc,char**argv){
  /* args: seed iters T0 T1 period outfile mask infile */
  unsigned long long seed = strtoull(argv[1],0,10);
  long iters = atol(argv[2]);
  double T0 = atof(argv[3]), T1 = atof(argv[4]);
  long period = atol(argv[5]);
  const char* out = argv[6];
  const char* mask = argv[7];
  LAM = atof(argv[8]);
  const char* in = (argc>9)?argv[9]:0;
  rngstate = seed*2654435761ULL + 88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  setup();
  nfree=0;
  for(int c=0;c<K;c++){ freemask[c] = (mask[c]=='1'); if(freemask[c]) freecols[nfree++]=c; }
  if(nfree==0){fprintf(stderr,"no free cols\n");return 1;}
  if(in){ loadMat(in,&M[0][0]); }
  else { for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=(unsigned char)(rnd64()%3); }
  rebuild();
  bestTot=tot; memcpy(bestM,M,sizeof(M));
  writeOutMat(out,&bestM[0][0]);
  fprintf(stderr,"start tot %d nfree %d\n",tot,nfree);
  int co[105], cn[105]; double T=T0; double lam=LAM;
  for(long it=0; it<iters; it++){
    long ph = period? (it%period) : it;
    long plen = period? period : iters;
    if((it&255)==0){ T = T0*pow(T1/T0,(double)ph/(double)plen); lam = LAM * (1.0 - 2.0*(double)it/(double)iters); if(lam<0)lam=0; }
    int r = (int)(rnd64()%R);
    int c = freecols[(int)(rnd64()%(unsigned)nfree)];
    int a = M[r][c];
    int b = (int)(rnd64()%3);
    if(b==a) continue;
    int delta=0;
    TI* ti = info[c];
    unsigned char* pr = prod[r][c];
    for(int t=0;t<105;t++){
      int P = prod[r][ti[t].o1][ti[t].m1] + prod[r][ti[t].o2][ti[t].m2];
      int c_old = P + pr[ti[t].mc];
      int c_new = P + mulv[b][ti[t].mc];
      co[t]=c_old; cn[t]=c_new;
      int x = cnt[ti[t].trip][c_old], y = cnt[ti[t].trip][c_new];
      if(x==1) delta--;
      if(y==0) delta++;
    }
    int dD=0; int po[15],pn_[15];
    { int m=0; for(int o=0;o<K;o++){ if(o==c) continue; int i=c<o?c:o, j=c<o?o:c, vo=M[r][o];
        int oi1=c==i?a:vo, oj1=c==i?vo:a, oi2=c==i?b:vo, oj2=c==i?vo:b;
        po[m]=pc[i][j][oi1][oj1]; pn_[m]=pc[i][j][oi2][oj2];
        int x=po[m], y=pn_[m];
        if(x==3) dD+=1; if(y==2) dD-=1;
        m++; } }
    int accept;
    if(delta - lam*dD >=0) accept=1;
    else accept = (rnd01() < exp(((double)delta-lam*dD)/T));
    if(accept){
      for(int t=0;t<105;t++){ int tr=ti[t].trip; cnt[tr][co[t]]--; cnt[tr][cn[t]]++; }
      tot += delta;
      { int m=0; for(int o=0;o<K;o++){ if(o==c) continue; int i=c<o?c:o, j=c<o?o:c, vo=M[r][o];
          int oi1=c==i?a:vo, oj1=c==i?vo:a, oi2=c==i?b:vo, oj2=c==i?vo:b;
          pc[i][j][oi1][oj1]--; pc[i][j][oi2][oj2]++; m++; (void)m; } }
      D += dD;
      M[r][c]=(unsigned char)b;
      for(int i=0;i<3;i++) pr[i]=(unsigned char)mulv[b][i];
      if(tot>bestTot){ bestTot=tot; memcpy(bestM,M,sizeof(M)); writeOutMat(out,&bestM[0][0]); }
    }
  }
  printf("best %d\n", bestTot);
  return 0;
}
