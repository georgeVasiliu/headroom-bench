#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MAXC 8

static int nb[N][6];
static int bestpath[N], bestlen=0;
static clock_t t0;
static int stamp[N], curstamp=0;
static int qq[N];
static unsigned long long htab[1<<16];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

typedef struct { unsigned char cnt[N]; unsigned char inp[N]; int end; int len; int *path; int score; } State;

static void savebest(const char*fn){
  FILE*f=fopen(fn,"w"); if(!f)return;
  for(int i=0;i<bestlen;i++){int v=bestpath[i];int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static void loadinc(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return; int x,y,z,c=0;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ bestpath[c++]=((x*NY+y)*NZ+z); }
  fclose(f); if(c>bestlen) bestlen=c;
}
static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int k=0;
    nb[v][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nb[v][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nb[v][k++]=(x*NY+((y+1)%NY))*NZ+z;
    nb[v][k++]=(x*NY+((y+NY-1)%NY))*NZ+z;
    nb[v][k++]=(x*NY+y)*NZ+((z+1)%NZ);
    nb[v][k++]=(x*NY+y)*NZ+((z+NZ-1)%NZ);
  }
}
static int reachOf(const unsigned char*cnt,const unsigned char*inp,int end,int len){
  curstamp++;
  int head=0,tail=0; qq[tail++]=end; stamp[end]=curstamp; int cn=0;
  while(head<tail){
    int u=qq[head++];
    if(u!=end) cn++;
    if(u==end){ for(int i=0;i<6;i++){int w=nb[u][i]; if(stamp[w]==curstamp)continue; if(!inp[w]&&cnt[w]==1){stamp[w]=curstamp;qq[tail++]=w;}} }
    else { for(int i=0;i<6;i++){int w=nb[u][i]; if(stamp[w]==curstamp)continue; if(!inp[w]&&cnt[w]==0){stamp[w]=curstamp;qq[tail++]=w;}} }
  }
  return len+cn;
}
static int boundScore(State*s){ return reachOf(s->cnt,s->inp,s->end,s->len); }
/* two-ply: max over grandchildren */
static unsigned char tcnt[N], tinp[N];
static int bound2(State*s){
  int best=-1;
  for(int i=0;i<6;i++){
    int w=nb[s->end][i]; if(s->inp[w]||s->cnt[w]!=1) continue;
    memcpy(tcnt,s->cnt,N); memcpy(tinp,s->inp,N);
    tinp[w]=1; for(int j=0;j<6;j++) tcnt[nb[w][j]]++;
    int v=reachOf(tcnt,tinp,w,s->len+1);
    if(v>best)best=v;
  }
  if(best<0) best=s->len;
  return best;
}
static int cmp(const void*a,const void*b){ const State*x=*(const State*const*)a; const State*y=*(const State*const*)b; return y->score - x->score; }

static void runbeam(int K,double tlim,int jitter,int look){
  int cap=K>N?K:N;
  State *cur=malloc(sizeof(State)*cap), *ch=malloc(sizeof(State)*cap*MAXC);
  State **list=malloc(sizeof(State*)*cap*MAXC);
  int ncur=0;
  for(int v=0;v<N;v++){
    State*s=&cur[ncur]; memset(s->cnt,0,N); memset(s->inp,0,N);
    s->inp[v]=1; for(int i=0;i<6;i++) s->cnt[nb[v][i]]++;
    s->end=v; s->len=1; s->path=malloc(sizeof(int)); s->path[0]=v; ncur++;
  }
  for(int lev=1;lev<N;lev++){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
    int nn=0; memset(htab,0,sizeof(htab));
    for(int si=0;si<ncur;si++){
      State*s=&cur[si];
      int c[6],m=0;
      for(int i=0;i<6;i++){int w=nb[s->end][i]; if(!s->inp[w]&&s->cnt[w]==1)c[m++]=w;}
      for(int j=0;j<m;j++){
        int w=c[j]; if(nn>=cap*MAXC)break;
        State*d=&ch[nn];
        memcpy(d->cnt,s->cnt,N); memcpy(d->inp,s->inp,N);
        d->inp[w]=1; for(int i=0;i<6;i++) d->cnt[nb[w][i]]++;
        d->end=w; d->len=s->len+1;
        { unsigned long long h=1469598103934665603ULL;
          for(int q=0;q<N;q++){ h=(h+d->inp[q]+1)*1099511628211ULL; }
          h^=h>>29; if(!h)h=1;
          unsigned idx=(unsigned)(h&((1u<<16)-1)); int dup=0;
          while(htab[idx]){ if(htab[idx]==h){dup=1;break;} idx=(idx+1)&((1u<<16)-1); }
          if(dup) continue; htab[idx]=h; }
        d->path=malloc(sizeof(int)*d->len); memcpy(d->path,s->path,sizeof(int)*s->len); d->path[s->len]=w;
        d->score=boundScore(d);
        if(d->len>bestlen){bestlen=d->len;memcpy(bestpath,d->path,sizeof(int)*d->len);savebest("/work/best.txt");}
        list[nn]=d; nn++;
      }
    }
    if(!nn)break;
    if(look){
      /* rank by 1-ply, take top 2K, rescore with 2-ply */
      qsort(list,nn,sizeof(State*),cmp);
      int m2 = 2*K<nn?2*K:nn;
      for(int i=0;i<m2;i++) list[i]->score = bound2(list[i])*64 + (jitter?(int)(rnd()%(unsigned)jitter):0);
    } else if(jitter){
      for(int i=0;i<nn;i++) list[i]->score = list[i]->score*64 + (int)(rnd()%(unsigned)jitter);
    }
    qsort(list,nn,sizeof(State*),cmp);
    int keep=nn<K?nn:K;
    for(int i=0;i<ncur;i++) free(cur[i].path);
    for(int i=0;i<keep;i++) cur[i]=*list[i];
    for(int i=keep;i<nn;i++) free(list[i]->path);
    ncur=keep;
  }
  for(int i=0;i<ncur;i++) free(cur[i].path);
  free(cur);free(ch);free(list);
}

int main(int argc,char**argv){
  build();
  int K=argc>1?atoi(argv[1]):200;
  double tlim=argc>2?atof(argv[2]):10.0;
  int jitter=argc>3?atoi(argv[3]):0;
  int look=argc>4?atoi(argv[4]):0;
  unsigned seed=argc>5?(unsigned)atoi(argv[5]):1;
  rs^=((unsigned long long)seed*2654435761ULL)|1;
  loadinc("/work/solution.txt");
  t0=clock();
  int runs=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    runbeam(K,tlim,jitter,look); runs++;
    if(runs>100000)break;
  }
  printf("beam4 K=%d jitter=%d look=%d runs=%d best=%d\n",K,jitter,look,runs,bestlen);
  savebest("/work/best.txt");
  return 0;
}
