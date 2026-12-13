#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NV 504
#define MAXL 520
static int nbr[NV][6];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}

typedef struct {
  unsigned char used[NV];
  unsigned char cnt[NV];
  short len;
  short e0,e1;
  short freec;
} St;

static int W;
static int bestLen=0, bestPath[MAXL];

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestLen;i++){int v=bestPath[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
  fclose(f);
}

int main(int argc,char**argv){
  W = argc>1?atoi(argv[1]):2000;
  double tl = argc>2?atof(argv[2]):20.0;
  int HOPT = argc>3?atoi(argv[3]):0;
  if(argc>4) rs = strtoull(argv[4],0,10)*2654435761ULL+12345;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z; int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={x,y,z}; w[d]=(w[d]+s+(d==0?7:(d==1?8:9)))%(d==0?7:(d==1?8:9));
      nbr[v][k++]=(w[0]*8+w[1])*9+w[2];
    }
  }
  St *A=malloc((size_t)W*sizeof(St)), *B=malloc((size_t)W*sizeof(St));
  int *PA=malloc((size_t)W*MAXL*sizeof(int)), *PB=malloc((size_t)W*MAXL*sizeof(int));
  int NCAP=W*12+16;
  int *cpar=malloc(NCAP*sizeof(int)),*cvert=malloc(NCAP*sizeof(int)),*cside=malloc(NCAP*sizeof(int)),*cscore=malloc(NCAP*sizeof(int));
  int *idxbuf=malloc(NCAP*sizeof(int));
  int n=0;
  for(int s=0;s<NV&&n<W;s++){
    St*st=&A[n];
    memset(st->used,0,NV);memset(st->cnt,0,NV);
    st->used[s]=1;
    for(int i=0;i<6;i++)st->cnt[nbr[s][i]]=1;
    st->cnt[s]=1;
    st->len=1;st->e0=s;st->e1=s;st->freec=NV-1-6;
    PA[n*MAXL]=s;
    n++;
  }
  clock_t t0=clock();
  int level=0;
  for(;;level++){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
    int nc=0;
    for(int i=0;i<n;i++){
      St*st=&A[i];
      for(int side=0;side<2;side++){
        if(side==1&&st->e1==st->e0)continue;
        int e=side?st->e1:st->e0;
        for(int j=0;j<6;j++){
          int u=nbr[e][j];
          if(st->used[u])continue;
          if(st->cnt[u]!=1)continue;
          int fr=st->freec;
          for(int k=0;k<6;k++){int w=nbr[u][k];if(st->cnt[w]==0)fr--;}
          int sc;
          if(HOPT==0) sc=fr;
          else if(HOPT==1){ /* warnsdorff: fewer onward candidates better */
            int oc=0;
            for(int k=0;k<6;k++){int w=nbr[u][k]; if(!st->used[w]&&w!=u&&st->cnt[w]<=1)oc++;}
            sc=1000-oc;
          } else sc=fr*4+(int)(rnd()&7);
          if(nc<NCAP){cpar[nc]=i;cvert[nc]=u;cside[nc]=side;cscore[nc]=sc;nc++;}
        }
      }
    }
    if(nc==0)break;
    if(level+1>bestLen){
      /* record some path */
      bestLen=level+1;
      memcpy(bestPath,PA+0*MAXL,4*A[0].len);
      save();
    }
    int take=nc<W?nc:W;
    int hist[1200];memset(hist,0,sizeof(hist));
    for(int i=0;i<nc;i++){int s=cscore[i];if(s<0)s=0;if(s>1199)s=1199;hist[s]++;}
    int cutoff=1199,acc=0;
    for(int s=1199;s>=0;s--){if(acc+hist[s]>=take){cutoff=s;break;}acc+=hist[s];}
    int m=0;
    for(int i=0;i<nc&&m<take;i++) if(cscore[i]>cutoff){idxbuf[m++]=i;}
    int need=take-m;
    if(need>0){
      int cnt2=0;
      for(int i=0;i<nc;i++) if(cscore[i]==cutoff)cnt2++;
      /* random selection without replacement */
      for(int i=0;i<nc&&need>0;i++){
        if(cscore[i]==cutoff){
          if((int)(rnd()%cnt2)<need){idxbuf[m++]=i;need--;}
          cnt2--;
        }
      }
    }
    /* materialize */
    for(int q=0;q<take;q++){
      int ci=idxbuf[q];
      St*src=&A[cpar[ci]],*dst=&B[q];
      *dst=*src;
      int u=cvert[ci];
      dst->used[u]=1;
      for(int k=0;k<6;k++){int w=nbr[u][k];if(src->cnt[w]==0)dst->freec--;dst->cnt[w]++;}
      dst->cnt[u]=1;
      if(cside[ci]==0){dst->e0=u;}else{dst->e1=u;}
      dst->len=src->len+1;
      int *ps=PA+cpar[ci]*MAXL, *pd=PB+q*MAXL;
      if(cside[ci]==0){
        memmove(pd+1,ps,4*src->len);
        pd[0]=u;
      } else {
        memcpy(pd,ps,4*src->len);
        pd[src->len]=u;
      }
    }
    /* swap */
    St*tmp=A;A=B;B=tmp;
    int*tp=PA;PA=PB;PB=tp;
    n=take;
  }
  fprintf(stderr,"beam done level=%d best=%d\n",level,bestLen);
  return 0;
}
