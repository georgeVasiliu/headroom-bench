#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define DX 7
#define DY 8
#define DZ 9
#define N (DX*DY*DZ)

static int adj[N][6];
static int posv[N];
static int cnt[N];
static int p[N];
static int len;
static int curp[N], curlen;
static int bestlen=0, bestp[N];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline int vid(int x,int y,int z){ return (x*DY+y)*DZ+z; }

static char *outpath;
static double tlimit;
static clock_t t0;
static double elapsed(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

void build(){
  int x,y,z,k;
  for(x=0;x<DX;x++)for(y=0;y<DY;y++)for(z=0;z<DZ;z++){
    int v=vid(x,y,z); k=0;
    adj[v][k++]=vid((x+1)%DX,y,z);
    adj[v][k++]=vid((x+DX-1)%DX,y,z);
    adj[v][k++]=vid(x,(y+1)%DY,z);
    adj[v][k++]=vid(x,(y+DY-1)%DY,z);
    adj[v][k++]=vid(x,y,(z+1)%DZ);
    adj[v][k++]=vid(x,y,(z+DZ-1)%DZ);
  }
}

void clearall(){ memset(posv,-1,sizeof(posv)); memset(cnt,0,sizeof(cnt)); len=0; }
static inline void addv(int w){ posv[w]=len; p[len++]=w; for(int i=0;i<6;i++) cnt[adj[w][i]]++; }
static inline void remlast(){ int w=p[len-1]; len--; posv[w]=-1; for(int i=0;i<6;i++) cnt[adj[w][i]]--; }

void savecopy(int *dst,int n){ memcpy(dst,p,n*sizeof(int)); }

void savetofile(){
  char tmp[512]; snprintf(tmp,sizeof(tmp),"%s.tmp",outpath);
  FILE*f=fopen(tmp,"w");
  if(!f) return;
  for(int i=0;i<bestlen;i++){
    int v=bestp[i]; int x=v/(DY*DZ), r=v%(DY*DZ), y=r/DZ, z=r%DZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  rename(tmp,outpath);
}

int onward(int w){
  int c=0;
  for(int i=0;i<6;i++){ int z=adj[w][i]; if(posv[z]==-1 && cnt[z]==0) c++; }
  return c;
}

int grow(int heur){
  int added=0;
  while(len<N){
    int u=p[len-1];
    int cand[6], nc=0;
    for(int i=0;i<6;i++){ int w=adj[u][i]; if(posv[w]==-1 && cnt[w]==1) cand[nc++]=w; }
    if(!nc) break;
    int w;
    if(heur==0) w=cand[ri(nc)];
    else {
      int bestc=1<<30, nbt=0, pick[6];
      for(int i=0;i<nc;i++){ int o=onward(cand[i]); if(o<bestc){bestc=o;nbt=0;pick[nbt++]=cand[i];} else if(o==bestc) pick[nbt++]=cand[i]; }
      w=pick[ri(nbt)];
    }
    addv(w); added++;
  }
  return added;
}

int doinsert(){
  int tot=0, changed=1;
  while(changed){
    changed=0;
    for(int w=0;w<N;w++){
      if(posv[w]!=-1) continue;
      if(cnt[w]!=2) continue;
      int a=-1,b=-1;
      for(int i=0;i<6;i++){ int z=adj[w][i]; if(posv[z]!=-1){ if(a<0)a=z; else b=z; } }
      if(a<0||b<0) continue;
      int ia=posv[a], ib=posv[b];
      if(ia>ib){int t=ia;ia=ib;ib=t;}
      if(ib!=ia+1) continue;
      int shift=len-(ia+1);
      memmove(&p[ia+2], &p[ia+1], shift*sizeof(int));
      p[ia+1]=w; posv[w]=ia+1;
      for(int t=ia+2;t<=len;t++) posv[p[t]]=t;
      len++;
      for(int i=0;i<6;i++) cnt[adj[w][i]]++;
      tot++; changed=1;
      break;
    }
  }
  return tot;
}

void reverse_path(){
  for(int i=0;i<len/2;i++){ int t=p[i]; p[i]=p[len-1-i]; p[len-1-i]=t; }
  for(int i=0;i<len;i++) posv[p[i]]=i;
}

void record(){
  if(len>bestlen){ bestlen=len; memcpy(bestp,p,len*sizeof(int)); savetofile(); }
}

int main(int argc,char**argv){
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
  tlimit = argc>2?atof(argv[2]):10.0;
  outpath = argc>3?argv[3]:"best.txt";
  int heur = argc>4?atoi(argv[4]):1;
  int K = argc>5?atoi(argv[5]):20;
  rs=seed*2654435761ULL+1234567ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd();
  build();
  t0=clock();
  long long iters=0, restarts=0;
  while(elapsed()<tlimit){
    clearall();
    addv(ri(N));
    grow(heur);
    doinsert();
    record();
    curlen=len; savecopy(curp,len);
    long long sinceimp=0;
    while(elapsed()<tlimit){
      iters++;
      // perturb
      if(ri(2)) reverse_path();
      int k=1+ri(K);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++) remlast();
      grow(heur);
      if(ri(2)) reverse_path();
      grow(heur);
      doinsert();
      if(len>bestlen) record();
      if(len>=curlen){
        curlen=len; savecopy(curp,len);
        if(len>bestlen) record();
        sinceimp=0;
      } else if(ri(100)<3){
        curlen=len; savecopy(curp,len);
        sinceimp=0;
      } else {
        // revert
        clearall(); for(int i=0;i<curlen;i++) addv(curp[i]);
      }
      sinceimp++;
      if(sinceimp>20000){ restarts++; break; }
    }
  }
  fprintf(stderr,"best=%d iters=%lld restarts=%lld\n",bestlen,iters,restarts);
  return 0;
}
