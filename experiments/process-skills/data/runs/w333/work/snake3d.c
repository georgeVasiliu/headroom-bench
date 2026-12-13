#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define CAP (2*N+16)

int nbr[N][6];
/* path stored in deque buf[lo..hi) */
int buf[CAP], lo, hi;
char inpath[N];
unsigned char cnt[N];
int bestpath[N], bestlen=0;
char *outfile;
int warnsdorff=1, randpick=15, trials=1;

static inline int vidx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static inline void getcoords(int v,int*c){ c[0]=v/(NY*NZ); c[1]=(v/NZ)%NY; c[2]=v%NZ; }

unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

void build(void){
  int c[3],d[3],dims[3]={NX,NY,NZ};
  for(int v=0;v<N;v++){
    getcoords(v,c); int k=0;
    for(int a=0;a<3;a++) for(int s=-1;s<=1;s+=2){
      d[0]=c[0];d[1]=c[1];d[2]=c[2];
      d[a]=(d[a]+s+dims[a])%dims[a];
      nbr[v][k++]=vidx(d[0],d[1],d[2]);
    }
  }
}
static inline int plen(void){ return hi-lo; }
void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=lo;i<hi;i++){}
  for(int i=0;i<bestlen;i++){int c[3];getcoords(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}
int posn[N];
static inline void addhead(int u){ inpath[u]=1; buf[--lo]=u; posn[u]=lo; for(int i=0;i<6;i++) cnt[nbr[u][i]]++; }
static inline void addtail(int u){ inpath[u]=1; buf[hi]=u; posn[u]=hi; hi++; for(int i=0;i<6;i++) cnt[nbr[u][i]]++; }
static inline void rmhead(void){ int u=buf[lo++]; inpath[u]=0; for(int i=0;i<6;i++) cnt[nbr[u][i]]--; }
static inline void rmtail(void){ int u=buf[--hi]; inpath[u]=0; for(int i=0;i<6;i++) cnt[nbr[u][i]]--; }
void reverse_path(void){
  int m=plen();
  for(int i=0;i<m/2;i++){ int a=buf[lo+i], b=buf[hi-1-i]; buf[lo+i]=b; buf[hi-1-i]=a; posn[a]=hi-1-i; posn[b]=lo+i; }
  if(m&1) posn[buf[lo+m/2]]=lo+m/2;
}
static inline void recenter(void){
  if(lo<4 || hi>CAP-4){ int m=plen(); int nl=(CAP-m)/2; int d=nl-lo; memmove(buf+nl, buf+lo, sizeof(int)*m); lo=nl; hi=nl+m; for(int i=0;i<m;i++) posn[buf[lo+i]]+=d; }
}

int cand[8];
static inline int gather(int endv){
  int n=0;
  for(int i=0;i<6;i++){int u=nbr[endv][i]; if(!inpath[u]&&cnt[u]==1) cand[n++]=u;}
  return n;
}
static inline int score(int u){
  int s=0;
  for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inpath[w]&&cnt[w]==1) s++;}
  return s;
}
int pick(int n){
  if(n==1) return cand[0];
  if(!warnsdorff || rndint(100)<randpick) return cand[rndint(n)];
  int bs=99,bi=0,ties=0;
  for(int i=0;i<n;i++){int s=score(cand[i]); if(s<bs){bs=s;bi=i;ties=1;} else if(s==bs) ties++;}
  if(ties>1){ int t=rndint(ties); for(int i=0;i<n;i++) if(score(cand[i])==bs){ if(t==0){return cand[i];} t--; } }
  return cand[bi];
}
int ru[8], rj[8];
int try_rotate(void){
  int endv=buf[hi-1], n=0;
  for(int i=0;i<6;i++){
    int u=nbr[endv][i];
    if(inpath[u]||cnt[u]!=2) continue;
    int j=-1;
    for(int k2=0;k2<6;k2++){ int w=nbr[u][k2]; if(inpath[w]&&w!=endv){ j=posn[w]; break; } }
    if(j<0) continue;
    if(hi-1-j<2) continue;
    ru[n]=u; rj[n]=j; n++;
  }
  if(!n) return 0;
  int t=rndint(n); int u=ru[t], j=rj[t];
  {int a[3],b[3],c[3];getcoords(endv,a);getcoords(u,b);getcoords(buf[j],c);fprintf(stderr,"ROT endv=(%d,%d,%d) u=(%d,%d,%d) w=(%d,%d,%d) j=%d k=%d m=%d\n",a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],j,hi-1-j,hi-lo);}
  int k=hi-1-j; int tmp[600];
  for(int i=0;i<k;i++){ tmp[i]=buf[--hi]; }
  inpath[u]=1; for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
  buf[hi]=u; posn[u]=hi; hi++;
  for(int i=0;i<k;i++){ buf[hi]=tmp[i]; posn[tmp[i]]=hi; hi++; }
  return 1;
}
int validate(const char*where){
  int m=plen();
  if(m<=0){fprintf(stderr,"EMPTY at %s\n",where);return 1;}
  static char seen[N];
  memset(seen,0,N);
  for(int i=0;i<m;i++){ int u=buf[lo+i]; if(u<0||u>=N){fprintf(stderr,"BADIDX %s\n",where);return 1;}
    if(seen[u]){fprintf(stderr,"DUP %s\n",where);return 1;} seen[u]=1;
    if(!inpath[u]){fprintf(stderr,"INPATH %s i=%d\n",where,i);return 1;}
    if(posn[u]!=lo+i){fprintf(stderr,"POSN %s i=%d\n",where,i);return 1;}
  }
  for(int i=0;i<N;i++){ int c=0; if(inpath[i]){for(int t=0;t<6;t++) if(inpath[nbr[i][t]]) c++; if(c!=cnt[i]){fprintf(stderr,"CNT %s\n",where);return 1;} } }
  for(int i=0;i<m;i++){
    if(i+1<m){ int ok=0; for(int t=0;t<6;t++) if(nbr[buf[lo+i]][t]==buf[lo+i+1]) ok=1; if(!ok){fprintf(stderr,"NOTADJ %s i=%d\n",where,i);return 1;} }
    for(int t=0;t<6;t++){ int w=nbr[buf[lo+i]][t]; if(inpath[w]){ int j=posn[w]-lo; if(j<0||j>=m){fprintf(stderr,"POSBAD %s\n",where);return 1;} if(j!=i+1&&j!=i-1){int a[3],b[3];getcoords(buf[lo+i],a);getcoords(buf[lo+j],b);fprintf(stderr,"CHORD %s i=%d j=%d m=%d A=(%d,%d,%d) B=(%d,%d,%d) cntA=%d cntB=%d\n",where,i,j,m,a[0],a[1],a[2],b[0],b[1],b[2],cnt[buf[lo+i]],cnt[buf[lo+j]]);return 1;} } }
  }
  return 0;
}
void extend(void){
  if(plen()<=0) return;
  if(validate("extstart")) exit(3);
  while(1){
    recenter();
    int e0=rndint(2), done=0;
    for(int t=0;t<2;t++){
      int which=(t==0)?e0:1-e0;
      int endv = which? buf[hi-1] : buf[lo];
      int n=gather(endv);
      if(n>0){ int u=pick(n); if(which) addtail(u); else addhead(u); done=1; break; }
    }
    if(done) continue;
    if(try_rotate()){ if(validate("rot1")) exit(3); continue; }
    reverse_path();
    if(try_rotate()){ if(validate("rot2")) exit(3); continue; }
    break;
  }
  if(validate("extend")) exit(3);
}

/* state save/restore */
int sbuf[CAP]; int sblen; char sinpath[N]; unsigned char scnt[N]; int sposn[N];
void save_state(void){ int m=plen(); memcpy(sbuf,buf+lo,sizeof(int)*m); sblen=m; memcpy(sinpath,inpath,N); memcpy(scnt,cnt,N); memcpy(sposn,posn,sizeof(posn)); }
void restore_state(void){ lo=hi=CAP/2; memcpy(buf+lo,sbuf,sizeof(int)*sblen); hi=lo+sblen; memcpy(inpath,sinpath,N); memcpy(cnt,scnt,N); memcpy(posn,sposn,sizeof(posn)); }

void set_best(void){
  bestlen=plen(); for(int i=0;i<bestlen;i++) bestpath[i]=buf[lo+i];
  savebest();
}
void load_best(void){
  memset(inpath,0,N); memset(cnt,0,N);
  lo=hi=CAP/2;
  for(int i=0;i<bestlen;i++){ int u=bestpath[i]; posn[u]=hi; buf[hi++]=u; inpath[u]=1; for(int j=0;j<6;j++) cnt[nbr[u][j]]++; }
}
void init_from(int v){
  memset(inpath,0,N); memset(cnt,0,N); lo=hi=CAP/2; addtail(v);
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 1;
  outfile = argc>3? argv[3] : "/work/best.txt";
  rngstate = seed*2654435761ULL+88172645463325252ULL; if(!rngstate) rngstate=1;
  build();
  clock_t t0=clock();
  long long totalit=0;
  /* initial: greedy from several random starts */
  int beststart=0;
  for(int s=0;s<40;s++){
    init_from(rndint(N)); extend();
    if(plen()>bestlen) set_best();
  }
  int run=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    run++;
    /* sample params */
    int Kmax = 3 + rndint(30);
    trials = 1 + rndint(3);
    warnsdorff = (rndint(4)!=0);
    randpick = rndint(40);
    if(run%3==1){ load_best(); } else { init_from(rndint(N)); }
    extend();
    if(plen()>bestlen) set_best();
    int sinceimp=0;
    int maxiter = 20000 + rndint(60000);
    for(int it=0; it<maxiter; it++){
      if((it&1023)==0){ double e2=(double)(clock()-t0)/CLOCKS_PER_SEC; if(e2>timelimit) break; }
      int k=1+rndint(Kmax);
      int which=rndint(2);
      int L=plen();
      if(L<2){ load_best(); L=plen(); if(L<2){ init_from(rndint(N)); L=1; } }
      if(k>=L) k=L-1;
      if(k<1) k=1;
      if(L-k<1) k=L-1;
      if(which){ for(int i=0;i<k;i++) rmtail(); } else { for(int i=0;i<k;i++) rmhead(); }
      if(validate("kick")) exit(3);
      if(trials>1){
        save_state();
        extend();
        int bl=plen();
        for(int t=1;t<trials;t++){
          if(plen()>bl){ bl=plen(); save_state(); }
          restore_state(); extend();
        }
        if(plen()<bl) restore_state();
        if(validate("trials")) exit(3);
      } else extend();
      totalit++;
      if(plen()>bestlen){ set_best(); sinceimp=0; }
      else sinceimp++;
      if(sinceimp>300){
        if(rndint(2)) load_best(); else init_from(rndint(N));
        extend();
        if(plen()>bestlen) set_best();
        sinceimp=0; Kmax=3+rndint(30);
      } else if(sinceimp>40 && (sinceimp%17)==0){ load_best(); extend(); }
    }
  }
  fprintf(stderr,"best %d totalit %lld\n",bestlen,totalit);
  return 0;
}
