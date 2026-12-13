#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N 504

int nb[N][6];
unsigned char inS[N];
int cnt[N];
int path[N], bestPath[N], best;
int pos[N];
unsigned long long rs;
clock_t t0;
double tlimit;
char outfile[256]="best2.txt";
long long moves, kicks;

unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
int rnd(int n){ return (int)(xr()%(unsigned)n); }

void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<best;i++){ int v=bestPath[i];
    fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ); }
  fclose(f);
}
void reset(void){ memset(inS,0,N); memset(cnt,0,N*sizeof(int)); memset(pos,0xff,N*sizeof(int)); }
void push(int v,int p){
  inS[v]=1; pos[v]=p;
  for(int i=0;i<6;i++) cnt[nb[v][i]]++;
}
void popv(int v){
  inS[v]=0; pos[v]=-1;
  for(int i=0;i<6;i++) cnt[nb[v][i]]--;
}

/* ---------- path ops ---------- */
int m;
/* extend at back with w */
void extBack(int w){ path[m]=w; push(w,m); m++; }
/* reverse whole path (rebuild state) */
void reverseAll(void){
  for(int i=0;i<m;i++) popv(path[i]);
  for(int i=0;i<m/2;i++){ int t=path[i]; path[i]=path[m-1-i]; path[m-1-i]=t; }
  for(int i=0;i<m;i++) push(path[i],i);
}
void extFront(int w){ reverseAll(); extBack(w); }
/* rotate at back with pivot index i, vertex u : path[0..i], u, path[m-1..i+1] */
void rotBack(int i,int u){
  int tmp[N];
  int j, k=0;
  for(j=0;j<=i;j++) tmp[k++]=path[j];
  tmp[k++]=u;
  for(j=m-1;j>i;j--) tmp[k++]=path[j];
  /* pop tail in reverse order (from back) */
  for(j=m-1;j>i;j--) popv(path[j]);
  /* now push u and tail in new order */
  int nm=k;
  for(j=i+1;j<nm;j++){ path[j]=tmp[j]; push(tmp[j],j); }
  m=nm;
}
/* rotate at front with pivot index j, vertex u: reverse(path[0..j]), u, path[j+1..] */
void rotFront(int j,int u){
  int tmp[N];
  int k=0;
  for(int q=j;q>=0;q--) tmp[k++]=path[q];
  tmp[k++]=u;
  for(int q=j+1;q<m;q++) tmp[k++]=path[q];
  /* pop whole path (back to front) and rebuild */
  for(int q=m-1;q>=0;q--) popv(path[q]);
  int nm=k;
  for(int q=0;q<nm;q++){ path[q]=tmp[q]; push(tmp[q],q); }
  m=nm;
}
void setPath(int *p,int len){
  for(int i=m-1;i>=0;i--) popv(path[i]);
  m=0;
  for(int i=0;i<len;i++){ path[i]=p[i]; push(p[i],i); }
  m=len;
}

int growBack(int noise){
  for(;;){
    int cur=path[m-1];
    int cand[6],opt[6],nc=0;
    for(int i=0;i<6;i++){ int w=nb[cur][i];
      if(!inS[w]&&cnt[w]==1){
        int o=0; for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0) o++; }
        cand[nc]=w; opt[nc]=o; nc++; } }
    if(!nc) return m;
    int bi=0,bv=opt[0]*8+(noise?rnd(noise):0);
    for(int i=1;i<nc;i++){ int v=opt[i]*8+(noise?rnd(noise):0); if(v<bv){bv=v;bi=i;} }
    extBack(cand[bi]);
  }
}

int oldmain(int argc,char**argv){
  tlimit = argc>1? atof(argv[1]) : 10.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs = argc>3? strtoull(argv[3],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  build(); t0=clock(); best=0; m=0; reset();
  /* init: randomized greedy */
  for(int rep=0;rep<200;rep++){
    reset(); m=0;
    int s0=rnd(N); extBack(s0);
    growBack(1+(rep%3));
    if(m>best){ best=m; memcpy(bestPath,path,m*sizeof(int)); savebest(); }
  }
  printf("init best %d t=%.2f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
  setPath(bestPath,best);
  int sinceKick=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    moves++;
    /* 1. direct extension at back */
    int did=0;
    {
      int cur=path[m-1];
      int cand[6],opt[6],nc=0;
      for(int i=0;i<6;i++){ int w=nb[cur][i];
        if(!inS[w]&&cnt[w]==1){
          int o=0; for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0) o++; }
          cand[nc]=w; opt[nc]=o; nc++; } }
      if(nc){
        int bi=0,bv=opt[0]*8+rnd(8);
        for(int i=1;i<nc;i++){ int v=opt[i]*8+rnd(8); if(v<bv){bv=v;bi=i;} }
        extBack(cand[bi]); did=1;
      }
    }
    if(!did){
      int cur=path[0];
      int cand[6],nc=0;
      for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1) cand[nc++]=w; }
      if(nc){ extFront(cand[rnd(nc)]); did=1; }
    }
    if(!did){
      /* rotations: back end */
      int cur=path[m-1], cands[N], pivs[N], nc=0;
      for(int i=0;i<6;i++){ int u=nb[cur][i];
        if(!inS[u]&&cnt[u]==2){
          for(int j=0;j<6;j++){ int p=nb[u][j]; if(inS[p]&&p!=cur){ cands[nc]=u; pivs[nc]=pos[p]; nc++; break; } } } }
      /* front end */
      int cur2=path[0];
      for(int i=0;i<6;i++){ int u=nb[cur2][i];
        if(!inS[u]&&cnt[u]==2){
          for(int j=0;j<6;j++){ int p=nb[u][j]; if(inS[p]&&p!=cur2){ cands[nc]=-1-u; pivs[nc]=pos[p]-1; nc++; break; } } } }
      if(nc){
        int k=rnd(nc);
        if(cands[k]>=0) rotBack(pivs[k],cands[k]);
        else rotFront(pivs[k],-1-cands[k]);
        did=1;
      }
    }
    if(did){
      sinceKick++;
      if(m>best){ best=m; memcpy(bestPath,path,m*sizeof(int)); savebest();
        printf("move %lld best %d t=%.2f\n",moves,best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
      continue;
    }
    /* stuck: kick */
    kicks++; sinceKick=0;
    if(rnd(4)==0 || m<10){
      reset(); m=0; extBack(rnd(N)); growBack(1+rnd(3));
    } else {
      int keep = m - 1 - rnd(m/3+1);
      if(keep<1) keep=1;
      for(int i=m-1;i>=keep;i--) popv(path[i]);
      m=keep;
      if(rnd(2)) reverseAll();
      growBack(1+rnd(4));
    }
    if(m>best){ best=m; memcpy(bestPath,path,m*sizeof(int)); savebest();
      printf("kick %lld best %d t=%.2f\n",moves,best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
  }
  printf("FINAL best %d moves %lld kicks %lld\n",best,moves,kicks);
  savebest();
  return 0;
}

int check(const char*where){
  int c2[N]; memset(c2,0,sizeof(c2));
  for(int i=0;i<m;i++) for(int j=0;j<6;j++) c2[nb[path[i]][j]]++;
  for(int v=0;v<N;v++){ if(c2[v]!=cnt[v]){ printf("%s: cnt mismatch v=%d cnt=%d real=%d m=%d\n",where,v,cnt[v],c2[v],m); return 1;} }
  for(int i=0;i<m;i++){ if(!inS[path[i]]){printf("%s: not inS\n",where);return 1;} if(pos[path[i]]!=i){printf("%s: pos mismatch i=%d pos=%d\n",where,i,pos[path[i]]);return 1;} }
  for(int i=0;i<m;i++) for(int j=0;j<6;j++){ int w=nb[path[i]][j]; if(inS[w] && abs(pos[w]-i)!=1){ printf("%s: CHORD i=%d w@%d m=%d\n",where,i,pos[w],m); return 1;} }
  return 0;
}
int main(int argc,char**argv){
  build(); rs=12345; t0=clock(); best=0; m=0; reset();
  reset(); m=0; extBack(0); growBack(1);
  printf("init len %d\n",m); if(check("init")) return 1;
  for(int iter=0;iter<400000;iter++){
    int did=0;
    { int cur=path[m-1]; int cand[6],opt[6],nc=0;
      for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ int o=0; for(int j=0;j<6;j++){int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0)o++;} cand[nc]=w;opt[nc]=o;nc++; } }
      if(nc){ int bi=0,bv=opt[0]*8+rnd(8); for(int i=1;i<nc;i++){int v=opt[i]*8+rnd(8); if(v<bv){bv=v;bi=i;}} extBack(cand[bi]); did=1; if(check("extBack")) return 1; } }
    if(!did){ int cur=path[0]; int cand[6],nc=0;
      for(int i=0;i<6;i++){int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1)cand[nc++]=w;}
      if(nc){ extFront(cand[rnd(nc)]); did=1; if(check("extFront")) return 1; } }
    if(!did){ int cur=path[m-1], cands[N], pivs[N], nc=0;
      for(int i=0;i<6;i++){int u=nb[cur][i]; if(!inS[u]&&cnt[u]==2){ for(int j=0;j<6;j++){int p=nb[u][j]; if(inS[p]&&p!=cur){cands[nc]=u;pivs[nc]=pos[p];nc++;break;} } } }
      int cur2=path[0];
      for(int i=0;i<6;i++){int u=nb[cur2][i]; if(!inS[u]&&cnt[u]==2){ for(int j=0;j<6;j++){int p=nb[u][j]; if(inS[p]&&p!=cur2){cands[nc]=-1-u;pivs[nc]=pos[p]-1;nc++;break;} } } }
      if(nc){ int k=rnd(nc);
        if(cands[k]>=0){ rotBack(pivs[k],cands[k]); if(check("rotBack")){printf("pivot=%d u=%d\n",pivs[k],cands[k]);return 1;} }
        else { rotFront(pivs[k],-1-cands[k]); if(check("rotFront")){printf("pivot=%d u=%d\n",pivs[k],-1-cands[k]);return 1;} }
        did=1; } }
    if(did) continue;
    if(rnd(4)==0||m<10){ reset(); m=0; extBack(rnd(N)); growBack(1+rnd(3)); }
    else { int keep=m-1-rnd(m/3+1); if(keep<1)keep=1; for(int i=m-1;i>=keep;i--) popv(path[i]); m=keep; if(rnd(2)) reverseAll(); growBack(1+rnd(4)); }
    if(check("kick")) return 1;
  }
  printf("all ok, m=%d\n",m);
  return 0;
}
