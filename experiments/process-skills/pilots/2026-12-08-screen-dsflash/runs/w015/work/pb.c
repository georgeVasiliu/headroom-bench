#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define R 31
#define K 16
static unsigned char M[R][K], bm[R][K];
static int pc[K][K][3][3];
static int defect, best;
static unsigned long long rs;
static inline unsigned long long rnd64(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(void){return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int pen(int n){return n<3?3-n:0;}
static void recompute(void){
  memset(pc,0,sizeof(pc));
  for(int r=0;r<R;r++)for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)pc[i][j][M[r][i]][M[r][j]]++;
  defect=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int a=0;a<3;a++)for(int b=0;b<3;b++)defect+=pen(pc[i][j][a][b]);
}
static void dump(const char*p){FILE*f=fopen(p,"w");for(int r=0;r<R;r++){for(int c=0;c<K;c++){fputc('0'+M[r][c],f);if(c<K-1)fputc(' ',f);}fputc('\n',f);}fclose(f);}
int main(int argc,char**argv){
  rs=strtoull(argv[1],0,10)*2654435761ULL+1234567; for(int i=0;i<10;i++)rnd64();
  double T0=atof(argv[2]),T1=atof(argv[3]); long iters=atol(argv[4]); long period=atol(argv[5]); const char*out=argv[6];
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd64()%3;
  recompute(); best=defect; memcpy(bm,M,sizeof(M)); dump(out);
  double T=T0;
  for(long it=0;it<iters;it++){
    long ph=period?(it%period):it, plen=period?period:iters;
    if((it&255)==0) T=T0*pow(T1/T0,(double)ph/(double)plen);
    int r=rnd64()%R, c=rnd64()%K, a=M[r][c], b=rnd64()%3;
    if(a==b)continue;
    int d=0;
    for(int o=0;o<K;o++){
      if(o==c)continue;
      int i=c<o?c:o, j=c<o?o:c, vo=M[r][o];
      int oi1=c==i?a:vo, oj1=c==i?vo:a;
      int oi2=c==i?b:vo, oj2=c==i?vo:b;
      d += pen(pc[i][j][oi1][oj1]-1)-pen(pc[i][j][oi1][oj1]);
      d += pen(pc[i][j][oi2][oj2]+1)-pen(pc[i][j][oi2][oj2]);
    }
    if(d<=0 || rnd01()<exp(-(double)d/T)){
      for(int o=0;o<K;o++){
        if(o==c)continue;
        int i=c<o?c:o, j=c<o?o:c, vo=M[r][o];
        int oi1=c==i?a:vo, oj1=c==i?vo:a;
        int oi2=c==i?b:vo, oj2=c==i?vo:b;
        pc[i][j][oi1][oj1]--; pc[i][j][oi2][oj2]++;
      }
      M[r][c]=b; defect+=d;
      if(defect<best){best=defect;memcpy(bm,M,sizeof(M));dump(out); if(best==0){printf("ZERO at iter %ld\n",it);return 0;}}
    }
  }
  printf("best defect %d\n",best);
  return 0;
}
