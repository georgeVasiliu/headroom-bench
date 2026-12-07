
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define R 31
#define K 16
static int M[R][K], B[R][K];
static int cnt[560][27];
static int tri[K][K][K];
static int et[K][105], ej[K][105], el[K][105], ewc[K][105], ewj[K][105], ewl[K][105];
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double urnd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int r=0;r<R;r++){for(int c=0;c<K;c++)fprintf(f,"%d%s",B[r][c],c==K-1?"\n":" ");}fclose(f);}
int main(int argc,char**argv){
  unsigned long long seed=atoll(argv[1]); double secs=atof(argv[2]),T0=atof(argv[3]),T1=atof(argv[4]);
  const char*out=argv[5]; const char*init=argc>6?argv[6]:NULL;
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xDEADBEEFCAFEBABEULL;for(int i=0;i<20;i++)rnd();
  int t=0;for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)tri[i][j][l]=t++;
  for(int c=0;c<K;c++){int n=0;for(int j=0;j<K;j++)for(int l=j+1;l<K;l++){if(j==c||l==c)continue;
    int a[3]={c,j,l};int w[3];
    /* sort */ int o[3]={c,j,l};for(int x=0;x<3;x++)for(int y=x+1;y<3;y++)if(o[y]<o[x]){int q=o[x];o[x]=o[y];o[y]=q;}
    for(int x=0;x<3;x++){for(int y=0;y<3;y++)if(o[y]==a[x])w[x]=(y==0?9:(y==1?3:1));}
    et[c][n]=tri[o[0]][o[1]][o[2]];ej[c][n]=j;el[c][n]=l;ewc[c][n]=w[0];ewj[c][n]=w[1];ewl[c][n]=w[2];n++;}}
  if(init){FILE*f=fopen(init,"r");for(int r=0;r<R;r++)for(int c=0;c<K;c++)if(fscanf(f,"%d",&M[r][c])!=1)return 2;fclose(f);}
  else for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd()%3;
  int score=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)for(int r=0;r<R;r++){int v=9*M[r][i]+3*M[r][j]+M[r][l];if(cnt[tri[i][j][l]][v]++==0)score++;}
  int best=score;memcpy(B,M,sizeof M);
  clock_t st=clock();double T=T0;long long it=0;int saved=best;double lastsave=0;
  printf("start %d\n",score);
  for(;;){
    if((it&8191)==0){double e=(double)(clock()-st)/CLOCKS_PER_SEC;if(e>=secs)break;T=T0*pow(T1/T0,e/secs);
      if(best>saved&&e-lastsave>1.0){save(out);saved=best;lastsave=e;}}
    it++;
    int r=rnd()%R,c=rnd()%K;int a=M[r][c];int b=(a+1+(rnd()&1))%3;
    int d=0;int*row=M[r];
    for(int n=0;n<105;n++){int base=ewj[c][n]*row[ej[c][n]]+ewl[c][n]*row[el[c][n]];int*ct=cnt[et[c][n]];
      d+=(ct[base+ewc[c][n]*b]==0)-(ct[base+ewc[c][n]*a]==1);}
    if(d>=0||urnd()<exp(d/T)){
      for(int n=0;n<105;n++){int base=ewj[c][n]*row[ej[c][n]]+ewl[c][n]*row[el[c][n]];int*ct=cnt[et[c][n]];
        ct[base+ewc[c][n]*b]++;ct[base+ewc[c][n]*a]--;}
      row[c]=b;score+=d;if(score>best){best=score;memcpy(B,M,sizeof M);}
    }
  }
  save(out);printf("iters %lld final %d best %d\n",it,score,best);return 0;}
