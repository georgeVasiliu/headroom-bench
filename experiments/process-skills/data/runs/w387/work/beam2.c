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
static void apply(St*s,int u,int side){
  s->used[u]=1;
  for(int k=0;k<6;k++){int w=nbr[u][k];if(s->cnt[w]==0)s->freec--;s->cnt[w]++;}
  s->cnt[u]=1;
  if(side==0)s->e0=u;else s->e1=u;
  s->len++;
}
/* deterministic-ish greedy completion; returns final len, fills path */
static int greedyFill(St*s,int*path,int len,int rndp){
  for(;;){
    int e0=s->e0,e1=s->e1;
    int c0[6],n0=0,c1[6],n1=0;
    for(int j=0;j<6;j++){int u=nbr[e0][j];if(!s->used[u]&&s->cnt[u]==1)c0[n0++]=u;}
    if(e1!=e0)for(int j=0;j<6;j++){int u=nbr[e1][j];if(!s->used[u]&&s->cnt[u]==1)c1[n1++]=u;}
    if(!n0&&!n1)return len;
    int side;
    if(!n0)side=1;else if(!n1)side=0;else if(n0<n1)side=0;else if(n1<n0)side=1;else side=(int)(rnd()&1);
    int*cs=side?c1:c0;int nc=side?n1:n0;
    int u;
    if(rndp&&(rnd()%100)<rndp)u=cs[rnd()%nc];
    else{int bc=99,bi=0;for(int i=0;i<nc;i++){int x=cs[i],o=0;for(int j=0;j<6;j++){int w=nbr[x][j];if(!s->used[w]&&s->cnt[w]==0)o++;}if(o<bc){bc=o;bi=i;}}u=cs[bi];}
    if(side==0){memmove(path+1,path,4*len);path[0]=u;}else path[len]=u;
    apply(s,u,side);
    len++;
  }
}

int main(int argc,char**argv){
  W = argc>1?atoi(argv[1]):2000;
  double tl = argc>2?atof(argv[2]):20.0;
  int HOPT = argc>3?atoi(argv[3]):0;
  int rndp = argc>4?atoi(argv[4]):0;
  if(argc>5) rs = strtoull(argv[5],0,10)*2654435761ULL+12345;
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
  int *idxbuf=malloc(NCAP*sizeof(int)),*idx2=malloc(NCAP*sizeof(int));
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
  St scratch; int pathbuf[MAXL];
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
          if(nc<NCAP){cpar[nc]=i;cvert[nc]=u;cside[nc]=side;cscore[nc]=fr;nc++;}
        }
      }
    }
    if(nc==0)break;
    if(level+1>bestLen){bestLen=level+1;memcpy(bestPath,PA,4*A[0].len);save();}
    int take=nc<W?nc:W;
    /* stage 1: keep top K by free score */
    int K = take*4; if(K>nc)K=nc;
    int hist[1200];memset(hist,0,sizeof(hist));
    for(int i=0;i<nc;i++){int s=cscore[i];if(s<0)s=0;if(s>1199)s=1199;hist[s]++;}
    int cutoff=1199,acc=0;
    for(int s=1199;s>=0;s--){if(acc+hist[s]>=K){cutoff=s;break;}acc+=hist[s];}
    int m1=0;
    for(int i=0;i<nc&&m1<K;i++)if(cscore[i]>cutoff)idx2[m1++]=i;
    int need=K-m1;
    if(need>0){int cnt2=0;for(int i=0;i<nc;i++)if(cscore[i]==cutoff)cnt2++;
      for(int i=0;i<nc&&need>0;i++)if(cscore[i]==cutoff){if((int)(rnd()%cnt2)<need){idx2[m1++]=i;need--;}cnt2--;}}
    if(HOPT==2){
      /* stage 2: look-ahead greedy completion */
      for(int q=0;q<m1;q++){
        int ci=idx2[q];
        scratch=A[cpar[ci]];
        int u=cvert[ci];
        int *ps=PA+cpar[ci]*MAXL;
        int len=scratch.len;
        if(cside[ci]==0){memmove(pathbuf+1,ps,4*len);pathbuf[0]=u;}
        else{memcpy(pathbuf,ps,4*len);pathbuf[len]=u;}
        apply(&scratch,u,cside[ci]);
        len++;
        int L=greedyFill(&scratch,pathbuf,len,rndp);
        cscore[ci]=1000+L; /* big offset so it sorts above free scores */
        if(L>bestLen){bestLen=L;memcpy(bestPath,pathbuf,4*L);save();}
      }
      /* now select top W among idx2 by cscore */
      int hist2[1600];memset(hist2,0,sizeof(hist2));
      for(int q=0;q<m1;q++){int s=cscore[idx2[q]];if(s<0)s=0;if(s>1599)s=1599;hist2[s]++;}
      int cut2=1599,acc2=0;
      for(int s=1599;s>=0;s--){if(acc2+hist2[s]>=take){cut2=s;break;}acc2+=hist2[s];}
      int m=0;
      for(int q=0;q<m1&&m<take;q++)if(cscore[idx2[q]]>cut2)idxbuf[m++]=idx2[q];
      int nd=take-m;
      if(nd>0){int cnt2=0;for(int q=0;q<m1;q++)if(cscore[idx2[q]]==cut2)cnt2++;
        for(int q=0;q<m1&&nd>0;q++)if(cscore[idx2[q]]==cut2){if((int)(rnd()%cnt2)<nd){idxbuf[m++]=idx2[q];nd--;}cnt2--;}}
      take=m;
    } else {
      for(int q=0;q<m1&&q<take;q++)idxbuf[q]=idx2[q];
      take=m1<take?m1:take;
    }
    for(int q=0;q<take;q++){
      int ci=idxbuf[q];
      St*src=&A[cpar[ci]],*dst=&B[q];
      *dst=*src;
      int u=cvert[ci];
      apply(dst,u,cside[ci]);
      int *ps=PA+cpar[ci]*MAXL,*pd=PB+q*MAXL;
      if(cside[ci]==0){memmove(pd+1,ps,4*src->len);pd[0]=u;}
      else{memcpy(pd,ps,4*src->len);pd[src->len]=u;}
    }
    St*tmp=A;A=B;B=tmp;
    int*tp=PA;PA=PB;PB=tp;
    n=take;
  }
  fprintf(stderr,"beam done level=%d best=%d\n",level,bestLen);
  return 0;
}
