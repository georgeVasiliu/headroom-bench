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
static unsigned char prod[R][K][3];   /* prod[r][o][i] = M[r][o]*mult[i] */
static const int mult[3] = {9,3,1};
static const int mulv[3][3] = {{0,0,0},{9,3,1},{18,6,2}}; /* mulv[val][idx] */
typedef struct { int trip, o1, o2, mc, m1, m2; } TI;
static TI info[K][105];
static int tot;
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
      int cols[3]; int k=0; cols[k++]=a; cols[k++]=b; cols[k++]=c;
      /* sort */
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
    if(n!=105){fprintf(stderr,"bad n %d\n",n);exit(1);}
  }
}

static void rebuild(void){
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)for(int i=0;i<3;i++) prod[r][c][i]=(unsigned char)mulv[M[r][c]][i];
  memset(cnt,0,sizeof(cnt));
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int tr=tripOf[i][j][l];
    for(int r=0;r<R;r++) cnt[tr][9*M[r][i]+3*M[r][j]+M[r][l]]++;
  }
  tot=computeTot();
}

static void writeOut(const char* path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<R;r++){ for(int c=0;c<K;c++){ fprintf(f,"%d",(int)M[r][c]); if(c<K-1) fputc(' ',f);} fputc('\n',f);}
  fclose(f);
}

int main(int argc,char**argv){
  unsigned long long seed = strtoull(argv[1],0,10);
  long iters = atol(argv[2]);
  double T0 = atof(argv[3]), T1 = atof(argv[4]);
  const char* out = argv[5];
  const char* in = (argc>6)?argv[6]:0;
  rngstate = seed*2654435761ULL + 88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  setup();
  if(in){
    FILE*f=fopen(in,"r");
    for(int r=0;r<R;r++)for(int c=0;c<K;c++){ int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"read err\n");exit(1);} M[r][c]=(unsigned char)v; }
    fclose(f);
  } else {
    for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=(unsigned char)(rnd64()%3);
  }
  rebuild();
  bestTot=tot; memcpy(bestM,M,sizeof(M));
  int co[105], cn[105];
  double T=T0;
  for(long it=0; it<iters; it++){
    if((it&1023)==0){ T = T0*pow(T1/T0,(double)it/(double)iters); }
    int r = (int)(rnd64()%R);
    int c = (int)(rnd64()%K);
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
    int accept;
    if(delta>=0) accept=1;
    else accept = (rnd01() < exp((double)delta/T));
    if(accept){
      for(int t=0;t<105;t++){ int tr=ti[t].trip; cnt[tr][co[t]]--; cnt[tr][cn[t]]++; }
      tot += delta;
      M[r][c]=(unsigned char)b;
      for(int i=0;i<3;i++) pr[i]=(unsigned char)mulv[b][i];
      if(tot>bestTot){ bestTot=tot; memcpy(bestM,M,sizeof(M)); }
    }
  }
  memcpy(M,bestM,sizeof(M));
  rebuild();
  writeOut(out);
  printf("best %d\n", bestTot);
  return 0;
}
