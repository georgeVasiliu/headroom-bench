#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int NB[NV][6];
unsigned char inS[NV];
int degS[NV];
int path[NV], plen;
int pos[NV];
int best[NV], bestlen=0;
unsigned long long rs=0x243F6A8885A308D3ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void initg(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    NB[v][c++]=vid((x+1)%NX,y,z);
    NB[v][c++]=vid((x+NX-1)%NX,y,z);
    NB[v][c++]=vid(x,(y+1)%NY,z);
    NB[v][c++]=vid(x,(y+NY-1)%NY,z);
    NB[v][c++]=vid(x,y,(z+1)%NZ);
    NB[v][c++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

void savebest(const char* fn){
  FILE* f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=best[i];
    int z=v%NZ, y=(v/NZ)%NY, x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

void loadfile(const char* fn){
  FILE* f=fopen(fn,"r");
  if(!f) return;
  int x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){
    if(bestlen<NV) best[bestlen++]=vid(x,y,z);
  }
  fclose(f);
}

void setpath(int len){
  plen=len;
  memset(inS,0,NV); memset(degS,0,NV);
  for(int i=0;i<plen;i++){ int v=path[i]; inS[v]=1; pos[v]=i; }
  for(int i=0;i<plen;i++){ int v=path[i]; for(int j=0;j<6;j++) degS[NB[v][j]]++; }
}

/* greedy extend from both ends with randomized warnsdorff */
void extend(int randomness){
  while(1){
    int fe=path[0], be=path[plen-1];
    int cf[6],ncf=0,cb[6],ncb=0;
    for(int i=0;i<6;i++){int u=NB[fe][i]; if(!inS[u]&&degS[u]==1) cf[ncf++]=u;}
    for(int i=0;i<6;i++){int u=NB[be][i]; if(!inS[u]&&degS[u]==1) cb[ncb++]=u;}
    if(ncf==0&&ncb==0) return;
    int atfront;
    if(ncf==0) atfront=0; else if(ncb==0) atfront=1; else atfront=(rnd()&1);
    int* cl=atfront?cf:cb; int ncl=atfront?ncf:ncb;
    int bu=-1,bw=1000,ties=0;
    for(int i=0;i<ncl;i++){
      int u=cl[i],w=0;
      for(int j=0;j<6;j++){int t=NB[u][j]; if(!inS[t]&&degS[t]==0) w++;}
      if(randomness && (int)(rnd()%100)<randomness){ /* random pick */ }
      if(w<bw){bw=w;bu=u;ties=1;}
      else if(w==bw){ ties++; if((rnd()%(unsigned)ties)==0) bu=u; }
    }
    if(randomness){
      int pick = cl[rnd()%ncl];
      if((int)(rnd()%100)<randomness) bu=pick;
    }
    if(atfront){
      memmove(path+1,path,plen*sizeof(int));
      path[0]=bu;
      for(int i=0;i<=plen;i++) pos[path[i]]=i;
    } else { path[plen]=bu; pos[bu]=plen; }
    plen++;
    inS[bu]=1;
    for(int j=0;j<6;j++) degS[NB[bu][j]]++;
  }
}

/* try insertions; returns number inserted */
int doInsert(void){
  int total=0;
  while(1){
    int found=-1;
    for(int v=0;v<NV && found<0;v++){
      if(inS[v]||degS[v]!=2) continue;
      int a=-1,b=-1;
      for(int j=0;j<6;j++){ int w=NB[v][j]; if(inS[w]){ if(a<0)a=w; else b=w; } }
      if(a<0||b<0) continue;
      if(pos[a]-pos[b]==1||pos[b]-pos[a]==1) found=v;
    }
    if(found<0) break;
    int v=found;
    int a=-1,b=-1;
    for(int j=0;j<6;j++){ int w=NB[v][j]; if(inS[w]){ if(a<0)a=w; else b=w; } }
    int pa=pos[a], pb=pos[b];
    int lo = pa<pb?pa:pb, hi = pa<pb?pb:pa;
    /* insert v between lo and hi */
    memmove(path+lo+2, path+lo+1, (plen-lo-1)*sizeof(int));
    path[lo+1]=v;
    plen++;
    for(int i=lo+1;i<plen;i++) pos[path[i]]=i;
    inS[v]=1;
    for(int j=0;j<6;j++) degS[NB[v][j]]++;
    total++;
  }
  return total;
}

int main(int argc,char**argv){
  initg();
  double tlim = argc>1?atof(argv[1]):10.0;
  loadfile("/work/best.txt");
  if(bestlen<2){ bestlen=0; }
  /* init working path from best */
  memcpy(path,best,bestlen*sizeof(int));
  setpath(bestlen);
  if(bestlen==0){ int st=rnd()%NV; path[0]=st; setpath(1); }
  clock_t t0=clock();
  long iters=0, impr=0;
  while(1){
    if((iters&15)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    iters++;
    /* perturbation: truncate at random k */
    int L=plen;
    int k;
    int mode = rnd()%100;
    if(mode<70){
      int w = 1 + rnd()%80;
      k = L - w; if(k<1) k=1;
    } else {
      k = 1 + rnd()%(L>1?L-1:1);
    }
    /* restore state to prefix k */
    for(int i=k;i<plen;i++){ int v=path[i]; inS[v]=0; }
    plen=k;
    memset(degS,0,NV);
    for(int i=0;i<plen;i++){ int v=path[i]; for(int j=0;j<6;j++) degS[NB[v][j]]++; }
    extend( (rnd()%100)<50 ? 10 : 0 );
    doInsert();
    if(plen>bestlen){
      bestlen=plen; memcpy(best,path,plen*sizeof(int)); impr++;
      savebest("/work/best.txt");
    }
    if(plen>=bestlen){
      /* keep current as working solution */
    } else {
      /* revert to best */
      memcpy(path,best,bestlen*sizeof(int));
      setpath(bestlen);
    }
  }
  printf("iters=%ld bestlen=%d impr=%ld\n",iters,bestlen,impr);
  savebest("/work/best.txt");
  return 0;
}
