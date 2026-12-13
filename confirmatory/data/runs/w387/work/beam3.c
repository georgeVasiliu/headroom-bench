#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int D0=7,D1=8,D2=9,NV;
static int *nbr; /* NV x 6 */
#define NB(i,k) nbr[(i)*6+(k)]
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
typedef struct { unsigned char *used,*cnt; short len,e0,e1; short freec; } St;
static int W,MAXL;
static int bestLen=0,*bestPath;

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestLen;i++){int v=bestPath[i];fprintf(f,"%d %d %d\n",v/(D1*D2),(v/D2)%D1,v%D2);}
  fclose(f);
}
static void apply(St*s,int u,int side){
  s->used[u]=1;
  for(int k=0;k<6;k++){int w=NB(u,k);if(s->cnt[w]==0)s->freec--;s->cnt[w]++;}
  s->cnt[u]=1;
  if(side==0)s->e0=u;else s->e1=u;
  s->len++;
}
static int greedyFill(St*s,int*path,int len,int rndp){
  for(;;){
    int e0=s->e0,e1=s->e1;
    int c0[6],n0=0,c1[6],n1=0;
    for(int j=0;j<6;j++){int u=NB(e0,j);if(!s->used[u]&&s->cnt[u]==1)c0[n0++]=u;}
    if(e1!=e0)for(int j=0;j<6;j++){int u=NB(e1,j);if(!s->used[u]&&s->cnt[u]==1)c1[n1++]=u;}
    if(!n0&&!n1)return len;
    int side;
    if(!n0)side=1;else if(!n1)side=0;else if(n0<n1)side=0;else if(n1<n0)side=1;else side=(int)(rnd()&1);
    int*cs=side?c1:c0;int nc=side?n1:n0;
    int u;
    if(rndp&&(int)(rnd()%100)<rndp)u=cs[rnd()%nc];
    else{int bc=99,bi=0;for(int i=0;i<nc;i++){int x=cs[i],o=0;for(int j=0;j<6;j++){int w=NB(x,j);if(!s->used[w]&&s->cnt[w]==0)o++;}if(o<bc){bc=o;bi=i;}}u=cs[bi];}
    if(side==0){memmove(path+1,path,4*len);path[0]=u;}else path[len]=u;
    apply(s,u,side);len++;
  }
}
static int candc(St*s,int e){
  int n=0;for(int j=0;j<6;j++){int u=NB(e,j);if(!s->used[u]&&s->cnt[u]==1)n++;}return n;
}
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  W=atoi(argv[4]); double tl=atof(argv[5]); int HOPT=atoi(argv[6]); int rndp=atoi(argv[7]);
  if(argc>8) rs=strtoull(argv[8],0,10)*2654435761ULL+12345;
  NV=D0*D1*D2; MAXL=NV+2;
  nbr=malloc(sizeof(int)*6*NV);
  int DD[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=(x*D1+y)*D2+z;int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={x,y,z};w[d]=(w[d]+s+DD[d])%DD[d];
      nbr[v*6+k++]=(w[0]*D1+w[1])*D2+w[2];
    }
  }
  St *A=malloc((size_t)W*sizeof(St)),*B=malloc((size_t)W*sizeof(St));
  for(int i=0;i<W;i++){A[i].used=malloc(NV);A[i].cnt=malloc(NV);B[i].used=malloc(NV);B[i].cnt=malloc(NV);}
  int *PA=malloc((size_t)W*MAXL*sizeof(int)),*PB=malloc((size_t)W*MAXL*sizeof(int));
  bestPath=malloc(4*MAXL);
  int NCAP=W*12+16;
  int *cpar=malloc(NCAP*4),*cvert=malloc(NCAP*4),*cside=malloc(NCAP*4),*cscore=malloc(NCAP*4);
  int *idxbuf=malloc(NCAP*4),*idx2=malloc(NCAP*4);
  int n=0;
  for(int s=0;s<NV&&n<W;s++){
    St*st=&A[n];
    memset(st->used,0,NV);memset(st->cnt,0,NV);
    st->used[s]=1;for(int i=0;i<6;i++)st->cnt[NB(s,i)]=1;st->cnt[s]=1;
    st->len=1;st->e0=s;st->e1=s;st->freec=NV-1-6;
    PA[n*MAXL]=s;n++;
  }
  clock_t t0=clock();int level=0;
  St scratch; scratch.used=malloc(NV);scratch.cnt=malloc(NV);
  int *pathbuf=malloc(4*MAXL);
  for(;;level++){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
    int nc=0;
    for(int i=0;i<n;i++){
      St*st=&A[i];
      for(int side=0;side<2;side++){
        if(side==1&&st->e1==st->e0)continue;
        int e=side?st->e1:st->e0;
        for(int j=0;j<6;j++){
          int u=NB(e,j);
          if(st->used[u])continue;
          if(st->cnt[u]!=1)continue;
          int fr=st->freec;
          for(int k=0;k<6;k++){int w=NB(u,k);if(st->cnt[w]==0)fr--;}
          int sc;
          if(HOPT==0)sc=fr;
          else if(HOPT==1)sc=fr*8+(int)(rnd()&7);
          else { /* candidate counts after move: compute on the fly */
            int oe=side?st->e0:st->e1; /* other end stays */
            int cu=0;
            for(int k=0;k<6;k++){int w=NB(u,k);if(!st->used[w]&&w!=u&&st->cnt[w]==0)cu++;}
            int co=0;
            for(int k=0;k<6;k++){int w=NB(oe,k);if(!st->used[w]&&w!=u&&st->cnt[w]==(w==u?2:1))co++;}
            if(HOPT==2)sc=fr+30*(cu+co);
            else if(HOPT==3)sc=100-(cu+co);
            else sc=fr*4-(cu+co);
          }
          if(nc<NCAP){cpar[nc]=i;cvert[nc]=u;cside[nc]=side;cscore[nc]=sc;nc++;}
        }
      }
    }
    if(nc==0)break;
    if(level+1>bestLen){bestLen=level+1;memcpy(bestPath,PA,4*A[0].len);save();}
    int take=nc<W?nc:W;
    int K = (HOPT==4)?take*4:take; if(K>nc)K=nc;
    int hist[1200];memset(hist,0,sizeof(hist));
    for(int i=0;i<nc;i++){int s=cscore[i];if(s<-500)s=-500;if(s>1199)s=1199;hist[s<0?0:s]++;}
    int cutoff=1199,acc=0;
    for(int s=1199;s>=0;s--){if(acc+hist[s]>=K){cutoff=s;break;}acc+=hist[s];}
    int m1=0;
    for(int i=0;i<nc&&m1<K;i++)if(cscore[i]>cutoff)idx2[m1++]=i;
    int need=K-m1;
    if(need>0){int cnt2=0;for(int i=0;i<nc;i++)if(cscore[i]==cutoff)cnt2++;
      for(int i=0;i<nc&&need>0;i++)if(cscore[i]==cutoff){if((int)(rnd()%cnt2)<need){idx2[m1++]=i;need--;}cnt2--;}}
    if(HOPT==4){
      for(int q=0;q<m1;q++){
        int ci=idx2[q];
        memcpy(scratch.used,A[cpar[ci]].used,NV);memcpy(scratch.cnt,A[cpar[ci]].cnt,NV);
        scratch.len=A[cpar[ci]].len;scratch.e0=A[cpar[ci]].e0;scratch.e1=A[cpar[ci]].e1;scratch.freec=A[cpar[ci]].freec;
        int u=cvert[ci];int*ps=PA+cpar[ci]*MAXL;int len=scratch.len;
        if(cside[ci]==0){memmove(pathbuf+1,ps,4*len);pathbuf[0]=u;}else{memcpy(pathbuf,ps,4*len);pathbuf[len]=u;}
        apply(&scratch,u,cside[ci]);len++;
        int L=greedyFill(&scratch,pathbuf,len,rndp);
        cscore[ci]=1000+L;
        if(L>bestLen){bestLen=L;memcpy(bestPath,pathbuf,4*L);save();}
      }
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
    } else { for(int q=0;q<m1&&q<take;q++)idxbuf[q]=idx2[q]; take=m1<take?m1:take; }
    for(int q=0;q<take;q++){
      int ci=idxbuf[q];St*src=&A[cpar[ci]],*dst=&B[q];
      memcpy(dst->used,src->used,NV);memcpy(dst->cnt,src->cnt,NV);
      dst->len=src->len;dst->e0=src->e0;dst->e1=src->e1;dst->freec=src->freec;
      int u=cvert[ci];apply(dst,u,cside[ci]);
      int*ps=PA+cpar[ci]*MAXL,*pd=PB+q*MAXL;
      if(cside[ci]==0){memmove(pd+1,ps,4*src->len);pd[0]=u;}else{memcpy(pd,ps,4*src->len);pd[src->len]=u;}
    }
    St*tmp=A;A=B;B=tmp;int*tp=PA;PA=PB;PB=tp;n=take;
  }
  fprintf(stderr,"done level=%d best=%d NV=%d\n",level,bestLen,NV);
  return 0;
}
