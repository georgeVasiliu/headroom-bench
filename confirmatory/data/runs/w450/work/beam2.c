#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 504
#define W 8
static int IDX[7][8][9]; static int CX[N],CY[N],CZ[N];
static int NBL[N][6];
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndn(int n){return (int)(rnd()% (uint64_t)n);}
static int bestlen=0,bestpath[N];
static void save(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<bestlen;i++)fprintf(f,"%d %d %d\n",CX[bestpath[i]],CY[bestpath[i]],CZ[bestpath[i]]);fclose(f);}
static int wa=1,wb=0,wc=0,noise=0;
typedef struct { uint16_t path[N]; uint64_t S[W]; uint8_t cnt[N]; uint16_t len; uint16_t nfree, none; int score; } St;
#define MAXB 6000
static St *beam,*beam2;
typedef struct { int score; int parent; int u; } Ch;
static Ch *ch;
static inline int isin(St*s,int v){return (s->S[v>>6]>>(v&63))&1;}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0; int B=argc>2?atoi(argv[2]):1000;
  wa=argc>3?atoi(argv[3]):1; wb=argc>4?atoi(argv[4]):0; wc=argc>5?atoi(argv[5]):0;
  noise=argc>6?atoi(argv[6]):0;
  if(argc>7) rngs=strtoull(argv[7],0,10)*2654435761ULL+12345;
  if(B>MAXB)B=MAXB;
  int n=0;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){IDX[x][y][z]=n;CX[n]=x;CY[n]=y;CZ[n]=z;n++;}
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=IDX[x][y][z],k=0;
    int nb[6][3]={{((x+1)%7),y,z},{((x+6)%7),y,z},{x,(y+1)%8,z},{x,(y+7)%8,z},{x,y,(z+1)%9},{x,y,(z+8)%9}};
    for(int i=0;i<6;i++){int u=IDX[nb[i][0]][nb[i][1]][nb[i][2]];NBL[v][k++]=u;}
  }
  beam=malloc(sizeof(St)*MAXB); beam2=malloc(sizeof(St)*MAXB); ch=malloc(sizeof(Ch)*MAXB*6);
  double t0=now(),dead=t0+tl; int runs=0;
  while(now()<dead){
    runs++;
    int s0=rndn(N);
    St*b=&beam[0]; memset(b,0,sizeof(St));
    b->len=1; b->path[0]=s0; b->S[s0>>6]|=1ULL<<(s0&63);
    for(int i=0;i<6;i++) b->cnt[NBL[s0][i]]=1;
    b->nfree=N-7; b->none=6;
    int nb=1;
    while(nb>0){
      if(now()>=dead) break;
      int nc=0;
      for(int i=0;i<nb;i++){
        St*s=&beam[i];
        int tail=s->path[s->len-1]; int buf[6],c=0;
        for(int j=0;j<6;j++){int u=NBL[tail][j]; if(!isin(s,u)&&s->cnt[u]==1) buf[c++]=u;}
        if(c==0){
          for(int a=0,bb=s->len-1;a<bb;a++,bb--){uint16_t t=s->path[a];s->path[a]=s->path[bb];s->path[bb]=t;}
          tail=s->path[s->len-1]; c=0;
          for(int j=0;j<6;j++){int u=NBL[tail][j]; if(!isin(s,u)&&s->cnt[u]==1) buf[c++]=u;}
          if(c==0){
            if(s->len>bestlen){bestlen=s->len;for(int k2=0;k2<s->len;k2++)bestpath[k2]=s->path[k2];save();fprintf(stderr,"%d %.2f\n",bestlen,now()-t0);}
            continue;
          }
        }
        for(int j=0;j<c;j++){
          int u=buf[j]; int nf=s->nfree, no=s->none;
          for(int k2=0;k2<6;k2++){int w=NBL[u][k2]; if(isin(s,w))continue; int cw=s->cnt[w];
            if(cw==0){nf--;no++;} else if(cw==1) no--;}
          no--; /* u itself was cnt==1 and leaves the pool */
          int sc=wa*nf+wb*no+wc*c + (noise? (int)(rnd()%(uint64_t)noise):0);
          Ch*cc=&ch[nc++]; cc->score=sc; cc->parent=i; cc->u=u;
        }
      }
      if(nc==0) break;
      if(nc>B){
        int lo=0,hi=nc-1,target=B-1;
        while(lo<hi){
          int p=ch[lo+rndn(hi-lo+1)].score; int i=lo,j=hi;
          while(i<=j){ while(ch[i].score>p)i++; while(ch[j].score<p)j--; if(i<=j){Ch t=ch[i];ch[i]=ch[j];ch[j]=t;i++;j--;} }
          if(target<=j)hi=j; else if(target>=i)lo=i; else break;
        }
        nc=B;
      }
      for(int i=0;i<nc;i++){
        St*s=&beam[ch[i].parent]; St*d=&beam2[i];
        memcpy(d,s,sizeof(St));
        int u=ch[i].u;
        for(int k2=0;k2<6;k2++){int w=NBL[u][k2]; if(!isin(s,w)){int cw=s->cnt[w]; if(cw==0){d->nfree--;d->none++;} else if(cw==1) d->none--;} d->cnt[w]++;}
        d->cnt[u]=1; /* |N(u) & S| after add = 1 */
        d->none--; if(d->none>60000) d->none=0;
        d->path[d->len]=u; d->len++; d->S[u>>6]|=1ULL<<(u&63);
      }
      St*t=beam;beam=beam2;beam2=t; nb=nc;
    }
  }
  printf("best %d runs %d\n",bestlen,runs);
  return 0;
}
