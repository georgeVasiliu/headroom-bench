#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#define MAXN 1024
#define MAXSET 32
int D0,D1,D2,N,NSET;
int nbc[MAXN], nb[MAXN][6];
typedef struct { uint64_t set[MAXSET]; int8_t adj[MAXN]; int16_t len,e1,e2; int32_t free_; uint64_t hash; } State;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static uint64_t zob[MAXN];
static State *cur,*nxt;
static int W;
typedef struct { int32_t parent; int32_t w; uint64_t hash; int32_t score; int8_t side; } Cand;
static Cand *cands; static int ncand;
static int32_t *seli; static int32_t *selres; static int nsel;
static inline int inset(State*s,int v){return (s->set[v>>6]>>(v&63))&1;}
static inline void setbit(State*s,int v){s->set[v>>6]|=1ULL<<(v&63);}
static inline void applyAdd(State*s,int w){ int wf=(s->adj[w]==0); setbit(s,w); int d=0; for(int j=0;j<nbc[w];j++){int u=nb[w][j]; if(!inset(s,u)&&s->adj[u]==0)d++; s->adj[u]++;} s->free_ -= d+wf; s->hash^=zob[w]; s->len++; }
static inline void undoAdd(State*s,int w){ uint64_t m=1ULL<<(w&63); s->set[w>>6]&=~m; int d=0; for(int j=0;j<nbc[w];j++){int u=nb[w][j]; s->adj[u]--; if(!inset(s,u)&&s->adj[u]==0)d++;} int wf=(s->adj[w]==0); s->free_ += d+wf; s->hash^=zob[w]; s->len--; }
static int added[MAXN];
static int rollout(State*s){
  int nadd=0, se1=s->e1, se2=s->e2;
  while(1){
    int opts[12],side[12],n=0;
    int e1=s->e1,e2=s->e2;
    for(int j=0;j<nbc[e1];j++){int w=nb[e1][j]; if(!inset(s,w)&&s->adj[w]==1){opts[n]=w;side[n]=0;n++;}}
    if(s->len>1)for(int j=0;j<nbc[e2];j++){int w=nb[e2][j]; if(!inset(s,w)&&s->adj[w]==1){opts[n]=w;side[n]=1;n++;}}
    if(!n)break;
    int p=rnd()%n;
    applyAdd(s,opts[p]);
    if(side[p]==0)s->e1=opts[p]; else s->e2=opts[p];
    added[nadd++]=opts[p];
  }
  int res=s->len;
  for(int i=nadd-1;i>=0;i--) undoAdd(s,added[i]);
  s->e1=se1; s->e2=se2;
  return res;
}
void saveState(State*s,const char*fn){
  int start=-1;
  for(int v=0;v<N;v++) if(inset(s,v)){int d=0;for(int j=0;j<nbc[v];j++)if(inset(s,nb[v][j]))d++; if(d<=1){start=v;break;}}
  if(start<0){fprintf(stderr,"no endpoint!\n");return;}
  FILE*f=fopen(fn,"w");
  int prev=-1,cv=start,cnt=0;
  while(1){
    int z=cv%D2,y=(cv/D2)%D1,x=cv/(D1*D2);
    fprintf(f,"%d %d %d\n",x,y,z); cnt++;
    int nx2=-1; for(int j=0;j<nbc[cv];j++){int u=nb[cv][j]; if(inset(s,u)&&u!=prev){nx2=u;break;}}
    if(nx2<0)break; prev=cv; cv=nx2;
  }
  fclose(f);
}
static int bestover=0;
static void maybeSave(State*s,const char*fn){ if(s->len>bestover){bestover=s->len; saveState(s,fn); fprintf(stderr,"over %d\n",bestover);} }
// select top K from scores[0..n-1]; mark in keep[]
static int *keepbuf;
static void selectTop(int32_t*sc,int n,int K,char*keep){
  if(n<=K){ for(int i=0;i<n;i++)keep[i]=1; return; }
  int lo=sc[0],hi=sc[0];
  for(int i=1;i<n;i++){if(sc[i]<lo)lo=sc[i]; if(sc[i]>hi)hi=sc[i];}
  int nbk=hi-lo+1; int *hist=calloc(nbk,sizeof(int));
  for(int i=0;i<n;i++)hist[sc[i]-lo]++;
  int acc=0,thr=lo-1;
  for(int s2=hi;s2>=lo;s2--){acc+=hist[s2-lo]; if(acc>=K){thr=s2;break;}}
  free(hist);
  int above=0; for(int i=0;i<n;i++) if(sc[i]>thr)above++;
  int need=K-above;
  for(int i=0;i<n;i++){ keep[i]=0; }
  for(int i=0;i<n;i++){ if(sc[i]>thr)keep[i]=1; else if(sc[i]==thr&&need>0){keep[i]=1;need--;} }
}
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  W=atoi(argv[4]); rs=strtoull(argv[5],0,10); double tl=atof(argv[6]); int JIT=atoi(argv[7]);
  const char*out=argv[8]; int RF=argc>9?atoi(argv[9]):4; int THRESH=argc>10?atoi(argv[10]):3000; int NROLL=argc>11?atoi(argv[11]):3;
  N=D0*D1*D2; NSET=(N+63)/64;
  for(int i=0;i<N;i++) zob[i]=((uint64_t)rnd()<<32)|rnd();
  int dims[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int id=(x*D1+y)*D2+z,k=0; int c[3]={x,y,z};
    for(int d=0;d<3;d++){ if(dims[d]<=2)continue;
      int a[3]={x,y,z}; a[d]=(c[d]+1)%dims[d]; nb[id][k++]=(a[0]*D1+a[1])*D2+a[2];
      a[d]=(c[d]+dims[d]-1)%dims[d]; nb[id][k++]=(a[0]*D1+a[1])*D2+a[2];
    }
    nbc[id]=k;
  }
  cur=malloc(sizeof(State)*W); nxt=malloc(sizeof(State)*W);
  cands=malloc(sizeof(Cand)*(size_t)W*12+16);
  seli=malloc(sizeof(int32_t)*(size_t)W*12+16); selres=malloc(sizeof(int32_t)*(size_t)W*12+16);
  keepbuf=malloc(sizeof(int)*(size_t)W*12+16);
  char *keep=malloc((size_t)W*12+16);
  size_t HS=1; while(HS<(size_t)W*24) HS<<=1;
  uint64_t *ht=malloc(sizeof(uint64_t)*HS); char *occ=malloc(HS);
  clock_t t0=clock();
  int ncur=0;
  for(int v=0;v<N&&ncur<W;v++){
    State*s=&cur[ncur]; memset(s,0,sizeof(State));
    s->e1=s->e2=v; s->free_=N; applyAdd(s,v); s->e1=s->e2=v;
    ncur++;
  }
  int bestlen=1;
  while(ncur>0){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
    ncand=0; memset(occ,0,HS);
    for(int i=0;i<ncur;i++){
      State*s=&cur[i];
      int ends[2]={s->e1,s->e2}; int ne=(s->len>1)?2:1;
      for(int ei=0;ei<ne;ei++){
        int e=ends[ei];
        for(int j=0;j<nbc[e];j++){
          int w=nb[e][j];
          if(inset(s,w)||s->adj[w]!=1)continue;
          applyAdd(s,w);
          int sc=s->free_*64;
          int c2=0; int ce1=(ei==0)?w:s->e1, ce2=(ei==1)?w:s->e2;
          for(int q=0;q<nbc[ce1];q++){int u=nb[ce1][q]; if(!inset(s,u)&&s->adj[u]==1)c2++;}
          if(s->len>1)for(int q=0;q<nbc[ce2];q++){int u=nb[ce2][q]; if(!inset(s,u)&&s->adj[u]==1)c2++;}
          sc+=c2*16;
          if(JIT>0)sc+=rnd()%JIT;
          uint64_t h=s->hash;
          undoAdd(s,w);
          size_t hp=h&(HS-1);
          while(occ[hp]){ if(ht[hp]==h)break; hp=(hp+1)&(HS-1); }
          if(occ[hp]&&ht[hp]==h) continue;
          occ[hp]=1; ht[hp]=h;
          cands[ncand].parent=i; cands[ncand].w=w; cands[ncand].hash=h; cands[ncand].score=sc; cands[ncand].side=ei; ncand++;
        }
      }
    }
    if(ncand==0)break;
    // stage A
    int K1=W*RF; if(K1>ncand)K1=ncand;
    int32_t *sc1=malloc(sizeof(int32_t)*ncand);
    for(int i=0;i<ncand;i++)sc1[i]=cands[i].score;
    selectTop(sc1,ncand,K1,keep); free(sc1);
    nsel=0;
    for(int i=0;i<ncand;i++) if(keep[i]) seli[nsel++]=i;
    int useRoll=(ncur<THRESH);
    if(useRoll){
      for(int t=0;t<nsel;t++){
        int i=seli[t];
        int tot=0;
        for(int rr=0;rr<NROLL;rr++){
          State tmp; memcpy(&tmp,&cur[cands[i].parent],sizeof(State));
          applyAdd(&tmp,cands[i].w);
          if(cands[i].side==0) tmp.e1=cands[i].w; else tmp.e2=cands[i].w;
          tot+=rollout(&tmp);
        }
        selres[t]=tot;
      }
    } else { for(int t=0;t<nsel;t++) selres[t]=cands[seli[t]].score; }
    // stage B: top W by selres
    selectTop(selres,nsel,W,keep);
    int nn=0;
    for(int t=0;t<nsel&&nn<W;t++){
      if(!keep[t])continue;
      int i=seli[t];
      State*d=&nxt[nn];
      memcpy(d,&cur[cands[i].parent],sizeof(State));
      applyAdd(d,cands[i].w);
      if(cands[i].side==0) d->e1=cands[i].w; else d->e2=cands[i].w;
      nn++;
    }
    if(nn==0)break;
    State*tp=cur; cur=nxt; nxt=tp; ncur=nn;
    bestlen=cur[0].len;
    if((bestlen%10)==0) fprintf(stderr,"level %d beam %d cand %d t=%.2f\n",bestlen,ncur,ncand,(double)(clock()-t0)/CLOCKS_PER_SEC);
  }
  printf("bestlen %d\n",bestlen);
  int bi=0; for(int i=0;i<ncur;i++) if(cur[i].len>cur[bi].len) bi=i;
  if(ncur>0) saveState(&cur[bi],out);
  return 0;
}
