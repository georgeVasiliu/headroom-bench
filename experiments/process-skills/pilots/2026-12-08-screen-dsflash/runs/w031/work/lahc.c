#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define R 31
#define K 16
#define NT 560
int M[R][K];
int trip[NT][3];
int eT[K][120], eIdxW[K][120], eA[K][120], eB[K][120], eC2[K][120];
int eN[K];
uint8_t cnt[NT*27];
int score;
int bestScore; int bestM[R][K];
const char*BESTOUT="/work/run_cur.txt";
static inline uint32_t rnd(uint64_t*s){*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;return (uint32_t)(*s>>11);}
static int A1[120],A2[120],A3[120];
static void fullInit(void){
  memset(cnt,0,sizeof(cnt));
  for(int tt=0;tt<NT;tt++){int i=trip[tt][0],j=trip[tt][1],l=trip[tt][2];
    for(int r=0;r<R;r++) cnt[tt*27+9*M[r][i]+3*M[r][j]+M[r][l]]++;}
  score=0; for(int tt=0;tt<NT;tt++){int c=0;for(int q=0;q<27;q++) if(cnt[tt*27+q])c++; score+=c;}
}
static void save(const char*out){
  FILE*f=fopen(out,"w"); for(int r=0;r<R;r++){for(int c=0;c<K;c++) fprintf(f,c?" %d":"%d",M[r][c]); fprintf(f,"\n");} fclose(f);
}
/* try move: returns delta, fills A1.. ; apply flag */
static inline int tryMove(int r,int c,int nv,int apply){
  int ov=M[r][c]; int ne=eN[c]; int delta=0;
  int *Ti=eT[c],*Ai=eA[c],*Bi=eB[c],*Ci=eC2[c],*Wi=eIdxW[c];
  for(int e=0;e<ne;e++){int tt=Ti[e];
    int base=9*M[r][Ai[e]]+3*M[r][Bi[e]]+M[r][Ci[e]];
    int o=base,n=base+Wi[e]*(nv-ov);
    A1[e]=tt;A2[e]=o;A3[e]=n;
    if(cnt[tt*27+o]==1) delta--;
    if(cnt[tt*27+n]==0) delta++;
  }
  if(apply){
    M[r][c]=nv; score+=delta;
    for(int e=0;e<ne;e++){int tt=A1[e]; cnt[tt*27+A2[e]]--; cnt[tt*27+A3[e]]++;}
    if(score>bestScore){bestScore=score; memcpy(bestM,M,sizeof(M)); save(BESTOUT);}
  }
  return delta;
}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  long long iters=argc>2?atoll(argv[2]):50000000LL;
  int L=argc>3?atoi(argv[3]):5000;
  int kick=argc>4?atoi(argv[4]):0;
  const char*inp=argc>5?argv[5]:"";
  const char*out=argc>6?argv[6]:"bb.txt"; BESTOUT=out;
  uint64_t s=seed*2862933555777941757ULL+3037000493ULL; if(!s)s=88172645463325252ULL;
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    trip[t][0]=i;trip[t][1]=j;trip[t][2]=l;
    int cols[3]={i,j,l};
    for(int qq=0;qq<3;qq++){int q=cols[qq];
      eT[q][eN[q]]=t;eA[q][eN[q]]=i;eB[q][eN[q]]=j;eC2[q][eN[q]]=l;
      eIdxW[q][eN[q]]=(qq==0)?9:((qq==1)?3:1); eN[q]++;}
    t++;
  }
  if(strlen(inp)>0){FILE*f=fopen(inp,"r");if(!f){printf("nofile\n");return 1;}
    for(int r=0;r<R;r++)for(int c=0;c<K;c++) if(fscanf(f,"%d",&M[r][c])!=1){printf("bad\n");return 1;} fclose(f);}
  else for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=(int)(rnd(&s)%3);
  for(int r=0;r<R;r++)for(int c=0;c<K;c++) if(M[r][c]>2||M[r][c]<0){printf("badval\n");return 1;}
  fullInit(); bestScore=score; memcpy(bestM,M,sizeof(M));
  int *hist=malloc(sizeof(int)*L); for(int i=0;i<L;i++) hist[i]=score;
  long long pos=0;
  for(long long it=0;it<iters;it++){
    int r=(int)(rnd(&s)%R), c=(int)(rnd(&s)%K);
    int ov=M[r][c]; int nv=ov+1+(int)(rnd(&s)%2); if(nv>2)nv-=3;
    int delta=tryMove(r,c,nv,0);
    int ns=score+delta;
    int hl=hist[pos];
    if(ns>=score || ns>=hl){ tryMove(r,c,nv,1); }
    hist[pos]=score;
    pos++; if(pos>=L)pos=0;
    if((it&4095)==0 && kick>0 && bestScore>0 && it>0 && (rnd(&s)%4096)==0){
      /* perturbation: randomize a few cells from best */
      memcpy(M,bestM,sizeof(M));
      int nk=1+(int)(rnd(&s)%8);
      for(int k=0;k<nk;k++){int rr=(int)(rnd(&s)%R),cc=(int)(rnd(&s)%K); M[rr][cc]=(int)(rnd(&s)%3);}
      fullInit();
    }
  }
  printf("seed %d L %d best %d\n",seed,L,bestScore);
  memcpy(M,bestM,sizeof(M)); save(out);
  return 0;
}
