#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 504
int X=7,Y=8,Z=9;
int adj[N][6];
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rn(int n){return (int)(rnd()%(unsigned long long)n);}
typedef struct {
  uint64_t in[8];
  unsigned char cnt[N];
  int hd,tl,free0;
  int dq[N];
} St;
static inline int lenof(St*s){return s->tl-s->hd+1;}
static inline int isin(St*s,int v){return (s->in[v>>6]>>(v&63))&1;}
static inline void sadd(St*s,int v){s->in[v>>6]|=1ULL<<(v&63);for(int i=0;i<6;i++){int u=adj[v][i];if(s->cnt[u]==0)s->free0--;s->cnt[u]++;}}
static inline void srem(St*s,int v){s->in[v>>6]&=~(1ULL<<(v&63));for(int i=0;i<6;i++){int u=adj[v][i];s->cnt[u]--;if(s->cnt[u]==0)s->free0++;}}
St *beam,*nbuf,*children; int B;
int *sc; int *idx;
int best[N],blen=0;
void saveres(){
  FILE*f=fopen("bbest.txt","w");for(int i=0;i<blen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);}fclose(f);
}
int rollout(St*s){
  int L;
  while(1){
    int e[2]={s->dq[s->tl],s->dq[s->hd]};
    int w=rn(2),cand[6],nc=0;
    for(int i=0;i<6;i++){int u=adj[e[w]][i];if(!isin(s,u)&&s->cnt[u]==1)cand[nc++]=u;}
    if(!nc){w^=1;for(int i=0;i<6;i++){int u=adj[e[w]][i];if(!isin(s,u)&&s->cnt[u]==1)cand[nc++]=u;}}
    if(!nc)break;
    int p=cand[rn(nc)];sadd(s,p);
    if(w==0)s->dq[++s->tl]=p;else s->dq[--s->hd]=p;
  }
  L=lenof(s);
  if(L>blen){blen=L;memcpy(best,s->dq+s->hd,sizeof(int)*L);}
  return L;
}
int cmpsc(const void*a,const void*b){int i=*(const int*)a,j=*(const int*)b;if(sc[i]!=sc[j])return sc[j]-sc[i];return i-j;}
int main(int argc,char**argv){
  B=atoi(argv[1]); int nroll=argc>2?atoi(argv[2]):1;
  if(argc>3)rs=strtoull(argv[3],0,10);
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z),d=0;
    for(int k=0;k<3;k++){int dd=(k==0?X:(k==1?Y:Z));for(int s=-1;s<=1;s+=2){int w[3]={x,y,z};w[k]=(w[k]+s+dd)%dd;int id=vid(w[0],w[1],w[2]);int dup=0;for(int q=0;q<d;q++)if(adj[v][q]==id)dup=1;if(!dup)adj[v][d++]=id;}}
    while(d<6)adj[v][d++]=adj[v][0];
  }
  beam=malloc(sizeof(St)*B*12);nbuf=malloc(sizeof(St)*B);
  children=malloc(sizeof(St)*B*12);
  sc=malloc(sizeof(int)*B*12);idx=malloc(sizeof(int)*B*12);
  /* init beam: all singletons */
  int nb=0;
  for(int v=0;v<N&&nb<B;v++){St*s=&beam[nb++];memset(s,0,sizeof(St));s->hd=N/2;s->tl=N/2-1;s->free0=N;s->dq[++s->tl]=v;sadd(s,v);}
  int level=0;
  while(1){
    int nc2=0;
    for(int bi=0;bi<nb;bi++){
      St*s=&beam[bi];
      int ends[2]={s->dq[s->tl],s->dq[s->hd]};
      for(int w=0;w<2;w++){
        int e=ends[w],cand[6],cc=0;
        for(int i=0;i<6;i++){int u=adj[e][i];if(!isin(s,u)&&s->cnt[u]==1)cand[cc++]=u;}
        for(int ci=0;ci<cc;ci++){
          St*c=&children[nc2];memcpy(c,s,sizeof(St));
          int u=cand[ci];sadd(c,u);
          if(w==0)c->dq[++c->tl]=u;else c->dq[--c->hd]=u;
          St tmp; int bs=0;
          for(int r=0;r<nroll;r++){memcpy(&tmp,c,sizeof(St));int L=rollout(&tmp);if(L>bs)bs=L;}
          sc[nc2]=bs;idx[nc2]=nc2;nc2++;
          if(nc2>=B*12-8)goto full;
        }
      }
    }
full:
    if(nc2==0)break;
    qsort(idx,nc2,sizeof(int),cmpsc);
    int keep=nc2<B?nc2:B;
    for(int i=0;i<keep;i++)memcpy(&nbuf[i],&children[idx[i]],sizeof(St));
    memcpy(beam,nbuf,sizeof(St)*keep);
    nb=keep;level++;
    if(level%10==0){printf("level %d nb %d blen %d\n",level,nb,blen);fflush(stdout);saveres();}
    if(level>N)break;
  }
  saveres();
  printf("final %d at level %d\n",blen,level);
}
