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
static int stamp[N], curstamp=0;
static int qq[N];
static clock_t t0;

typedef struct { unsigned char cnt[N]; unsigned char inp[N]; int end; int len; int *path; int score; } State;

static int boundScore(State*s){
  curstamp++;
  int head=0,tail=0;
  qq[tail++]=s->end; stamp[s->end]=curstamp;
  int cn=0;
  while(head<tail){
    int u=qq[head++];
    if(u!=s->end) cn++;
    if(u==s->end){
      for(int i=0;i<6;i++){int w=nb[u][i]; if(stamp[w]==curstamp)continue; if(!s->inp[w]&&s->cnt[w]==1){stamp[w]=curstamp;qq[tail++]=w;}}
    } else {
      for(int i=0;i<6;i++){int w=nb[u][i]; if(stamp[w]==curstamp)continue; if(!s->inp[w]&&s->cnt[w]==0){stamp[w]=curstamp;qq[tail++]=w;}}
    }
  }
  return s->len+cn;
}

static void savebest(const char*fn){
  FILE*f=fopen(fn,"w"); if(!f)return;
  for(int i=0;i<bestlen;i++){int v=bestpath[i];int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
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

static int cmp(const void*a,const void*b){ const State*x=*(const State*const*)a; const State*y=*(const State*const*)b; return y->score - x->score; }

int main(int argc,char**argv){
  build();
  int K=argc>1?atoi(argv[1]):200;
  double tlim=argc>2?atof(argv[2]):10.0;
  unsigned seed=argc>3?(unsigned)atoi(argv[3]):1;
  srand(seed);
  t0=clock();
  int cap = K>N?K:N;
  State *cur=malloc(sizeof(State)*cap);
  State *ch=malloc(sizeof(State)*cap*MAXC);
  State **list=malloc(sizeof(State*)*cap*MAXC);
  int ncur=0;
  for(int v=0;v<N;v++){
    State*s=&cur[ncur]; memset(s->cnt,0,N); memset(s->inp,0,N);
    s->inp[v]=1; for(int i=0;i<6;i++) s->cnt[nb[v][i]]++;
    s->end=v; s->len=1; s->path=malloc(sizeof(int)); s->path[0]=v;
    ncur++;
  }
  for(int lev=1; lev<N; lev++){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
    int nn=0;
    for(int si=0;si<ncur;si++){
      State*s=&cur[si];
      int c[6],m=0;
      for(int i=0;i<6;i++){int w=nb[s->end][i]; if(!s->inp[w]&&s->cnt[w]==1)c[m++]=w;}
      for(int j=0;j<m;j++){
        int w=c[j];
        if(nn>=cap*MAXC) break;
        State*d=&ch[nn];
        memcpy(d->cnt,s->cnt,N); memcpy(d->inp,s->inp,N);
        d->inp[w]=1; for(int i=0;i<6;i++) d->cnt[nb[w][i]]++;
        d->end=w; d->len=s->len+1;
        d->path=malloc(sizeof(int)*d->len);
        memcpy(d->path,s->path,sizeof(int)*s->len); d->path[s->len]=w;
        d->score=boundScore(d);
        if(d->len>bestlen){bestlen=d->len;memcpy(bestpath,d->path,sizeof(int)*d->len);savebest("/work/best.txt");}
        list[nn]=d; nn++;
      }
    }
    if(nn==0) break;
    qsort(list,nn,sizeof(State*),cmp);
    int keep = nn<K?nn:K;
    for(int i=0;i<ncur;i++) free(cur[i].path);
    for(int i=0;i<keep;i++) cur[i]=*list[i];
    for(int i=keep;i<nn;i++) free(list[i]->path);
    ncur=keep;
  }
  printf("beam K=%d best=%d\n",K,bestlen);
  savebest("/work/best.txt");
  return 0;
}
