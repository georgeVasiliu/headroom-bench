#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC 2209
typedef unsigned long long u64;
typedef __uint128_t u128;
int pcnt=0; int pcell[40000][7]; int nshapes=0; int shapes[8][7][2];
int *cellp[NC]; int cellpc[NC];
u64 occ[47];
int plist[4000]; int npieces=0;
int cellpiece[NC];
double tstart;
double nowt(){return (double)clock()/CLOCKS_PER_SEC;}
unsigned rs=123456789u;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static inline int canplace(int p){for(int i=0;i<7;i++){int c=pcell[p][i];if(occ[c/N]>>(c%N)&1)return 0;}return 1;}
static inline void doplace(int p){for(int i=0;i<7;i++){int c=pcell[p][i];occ[c/N]|=1ULL<<(c%N);}}
static inline void undoplace(int p){for(int i=0;i<7;i++){int c=pcell[p][i];occ[c/N]&=~(1ULL<<(c%N));}}
void addpiece(int p){int idx=npieces++;plist[idx]=p;for(int i=0;i<7;i++)cellpiece[pcell[p][i]]=idx;doplace(p);}
void delpiece(int idx){int p=plist[idx];for(int i=0;i<7;i++){int c=pcell[p][i];occ[c/N]&=~(1ULL<<(c%N));cellpiece[c]=-1;}npieces--;if(idx!=npieces){int q=plist[npieces];plist[idx]=q;for(int i=0;i<7;i++)cellpiece[pcell[q][i]]=idx;}}
int cmpint(const void*a,const void*b){return (*(int*)a)-(*(int*)b);}
void initshapes(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  int cand[16][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){cand[nc][i][0]=cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    for(int i=0;i<7;i++){cand[nc][i][0]=-cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
  }
  for(int c=0;c<nc;c++){
    int mnx=99,mny=99; for(int i=0;i<7;i++){if(cand[c][i][0]<mnx)mnx=cand[c][i][0];if(cand[c][i][1]<mny)mny=cand[c][i][1];}
    int a[7],aa[7]; for(int i=0;i<7;i++)a[i]=(cand[c][i][0]-mnx)*100+(cand[c][i][1]-mny);
    memcpy(aa,a,sizeof(a)); qsort(aa,7,sizeof(int),cmpint);
    int dup=0;
    for(int s=0;s<nshapes&&!dup;s++){int b[7];for(int i=0;i<7;i++)b[i]=shapes[s][i][0]*100+shapes[s][i][1];qsort(b,7,sizeof(int),cmpint);int eq=1;for(int i=0;i<7;i++)if(aa[i]!=b[i])eq=0;if(eq)dup=1;}
    if(dup)continue;
    for(int i=0;i<7;i++){shapes[nshapes][i][0]=cand[c][i][0]-mnx;shapes[nshapes][i][1]=cand[c][i][1]-mny;}
    nshapes++;
  }
  for(int s=0;s<nshapes;s++){
    int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int dy=0;dy+h<N;dy++)for(int dx=0;dx+w<N;dx++){
      for(int i=0;i<7;i++) pcell[pcnt][i]=(dy+shapes[s][i][1])*N+(dx+shapes[s][i][0]);
      pcnt++;
    }
  }
  for(int i=0;i<NC;i++){cellp[i]=malloc(sizeof(int)*64);cellpc[i]=0;}
  for(int p=0;p<pcnt;p++)for(int i=0;i<7;i++){int c=pcell[p][i];cellp[c][cellpc[c]++]=p;}
}
void reset(){memset(occ,0,sizeof(occ));npieces=0;for(int i=0;i<NC;i++)cellpiece[i]=-1;}
int greedy(int noise){
  reset();
  int buf[200];
  for(int pos=0;pos<NC;pos++){
    if(occ[pos/N]>>(pos%N)&1) continue;
    int nb=0;
    for(int i=0;i<cellpc[pos];i++){int p=cellp[pos][i];if(canplace(p))buf[nb++]=p;}
    if(!nb) continue;
    int pick;
    if(noise<=0) pick=buf[0];
    else {
      int k=1+(rnd()%noise); if(k>nb)k=nb;
      pick=buf[rnd()%nb];
      long bestscore=-1000000;
      for(int t=0;t<k;t++){int p=buf[rnd()%nb]; long s=0;
        for(int i=0;i<7;i++){int c=pcell[p][i];int x=c%N,y=c/N;s+=(long)y*100+x;}
        if(s>bestscore){bestscore=s;pick=p;}
      }
    }
    addpiece(pick);
  }
  return npieces;
}
/* region exact fill */
int rpos[NC];
int rcells[256]; int rn=0;
u128 rm0[256][64]; int rpid[256][64]; int rmn[256];
int rsol[64]; int rsol_n=0; int rcur[64]; int rcur_n=0;
long long rnodes,rlimit;
int rbest; int rbestn;
int rdfs(u128 covered,int cnt){
  rnodes++;
  if(rnodes>rlimit) return 0;
  int rem=0; { int w;
    for(int t=0;t<rn;t++){w=t>>6; if(!((unsigned long long)(covered>>(w*64))>>(t&63)&1ULL)) rem++; } }
  if(cnt+rem/7<=rbest) return 0;
  int j=0;
  while(j<rn){ int w=j>>6; if(!((unsigned long long)(covered>>(w*64))>>(j&63)&1ULL)) break; j++; }
  if(j>=rn){ if(cnt>rbest){rbest=cnt;rbestn=rcur_n;memcpy(rsol,rcur,sizeof(int)*rcur_n);} return 1; }
  for(int t=0;t<rmn[j];t++){
    u128 m=rm0[j][t];
    if(m & covered) continue;
    rcur[rcur_n++]=rpid[j][t];
    rdfs(covered|m,cnt+1);
    rcur_n--;
    if(rnodes>rlimit) return 0;
  }
  rdfs(covered|(((u128)1)<<j),cnt);
  return 0;
}
int removed[600]; int nremoved;
int applied[600]; int napplied;
/* try to exactly fill free cells of box; returns number of pieces placed, -1 fail */
int trybox(int x0,int y0,int x1,int y1,long long nodelimit,int bmax){
  int cntbox=0;
  nremoved=0;
  for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
    int c=y*N+x;
    if(!(occ[y]>>x&1)) cntbox++;
  }
  /* remove pieces intersecting box */
  for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
    int c=y*N+x; int pi=cellpiece[c];
    if(pi>=0){int p=plist[pi];int dup=0;for(int t=0;t<nremoved;t++)if(removed[t]==p){dup=1;break;}if(!dup)removed[nremoved++]=p;}
  }
  for(int t=0;t<nremoved;t++){int p=removed[t];int idx=cellpiece[pcell[p][0]];if(idx>=0)delpiece(idx);}
  /* build region */
  rn=0;
  for(int i=0;i<NC;i++) rpos[i]=-1;
  for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
    int c=y*N+x;
    if(!(occ[y]>>x&1)){ rcells[rn]=c; rpos[c]=rn; rn++; }
  }
  if(rn>250||rn<=0){ for(int t=0;t<nremoved;t++) addpiece(removed[t]); return -1; }
  /* precompute placement masks per cell */
  for(int j=0;j<rn;j++){
    int c=rcells[j]; rmn[j]=0;
    for(int i=0;i<cellpc[c];i++){
      int p=cellp[c][i];
      u128 m=0; int ok=1;
      for(int t2=0;t2<7;t2++){int cc=pcell[p][t2];int ri=rpos[cc];if(ri<0){ok=0;break;}m|=((u128)1)<<ri;}
      if(!ok) continue;
      if(rmn[j]<64){ rm0[j][rmn[j]]=m; rpid[j][rmn[j]]=p; rmn[j]++; }
    }
  }
  rbest=0; rbestn=0; rcur_n=0; rnodes=0; rlimit=nodelimit;
  rdfs(0,0);
  if(rbest>0){
    napplied=0;
    for(int t=0;t<rbestn;t++){addpiece(rsol[t]);applied[napplied++]=rsol[t];}
    return rbest;
  }
  /* revert */
  for(int t=0;t<nremoved;t++) addpiece(removed[t]);
  return -1;
}
int main(int argc,char**argv){
  double TL=argc>1?atof(argv[1]):30;
  int noise=argc>2?atoi(argv[2]):4;
  long long nodelim=argc>3?atoll(argv[3]):200000;
  int maxbox=argc>4?atoi(argv[4]):5;
  if(argc>5) rs=(unsigned)atoi(argv[5]);
  tstart=nowt();
  initshapes();
  { FILE*fs=fopen("start.txt","r");
    if(fs){ int m; if(fscanf(fs,"%d",&m)==1){ for(int i=0;i<m;i++){ int v[14]; for(int j=0;j<14;j++){ if(fscanf(fs,"%d",&v[j])!=1) break; }
      int cells[7]; for(int j=0;j<7;j++) cells[j]=v[2*j+1]*N+v[2*j];
      int pid=-1;
      for(int q=0;q<cellpc[cells[0]];q++){int p=cellp[cells[0]][q];int cnt=0;for(int t=0;t<7;t++)for(int u=0;u<7;u++)if(pcell[p][t]==cells[u])cnt++;if(cnt==7){pid=p;break;}}
      if(pid>=0) addpiece(pid);
    }} fclose(fs);} }
  fprintf(stderr,"placements %d\n",pcnt);
  int best=0; int bestsol[4000]; int bestn=0;
  int iter=0;
  int first=1;
  while(nowt()-tstart<TL){
    int g;
    if(first){first=0;g=npieces;} else g=greedy(noise);
    iter++;
    if(g>best){best=g;bestn=g;memcpy(bestsol,plist,sizeof(int)*g);
      FILE*f=fopen("best2.txt","w");fprintf(f,"%d\n",bestn);
      for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcell[p][j]%N,pcell[p][j]/N);fprintf(f,"\n");}
      fclose(f);}
    /* repair */
    for(int round=0;round<400 && nowt()-tstart<TL;round++){
      int nh=0; int holes[NC];
      for(int i=0;i<NC;i++) if(!(occ[i/N]>>(i%N)&1)) holes[nh++]=i;
      if(nh<=NC-7*315) break;
      int improved=0;
      for(int i=nh-1;i>0;i--){int j=rnd()%(i+1);int t=holes[i];holes[i]=holes[j];holes[j]=t;}
      for(int hi=0;hi<nh && nowt()-tstart<TL;hi++){
        int h=holes[hi]; if(occ[h/N]>>(h%N)&1) continue;
        int hx=h%N,hy=h/N;
        for(int s=2;s<=maxbox;s++){
          int x0=hx-s;if(x0<0)x0=0; int x1=hx+s;if(x1>N-1)x1=N-1;
          int y0=hy-s;if(y0<0)y0=0; int y1=hy+s;if(y1>N-1)y1=N-1;
          int before=npieces;
          int r=trybox(x0,y0,x1,y1,nodelim,4);
          if(r>0){
            if(npieces>before){improved=1;break;}
            for(int t=0;t<napplied;t++){int p=applied[t];int idx=cellpiece[pcell[p][0]];if(idx>=0)delpiece(idx);}
          }
        }
      }
      if(!improved) break;
    }
    if(npieces>best){
      best=npieces;bestn=npieces;memcpy(bestsol,plist,sizeof(int)*npieces);
      FILE*f=fopen("best2.txt","w");fprintf(f,"%d\n",bestn);
      for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcell[p][j]%N,pcell[p][j]/N);fprintf(f,"\n");}
      fclose(f);
      fprintf(stderr,"best=%d t=%.1f iter=%d\n",best,nowt()-tstart,iter);
    }
  }
  fprintf(stderr,"iters=%d best=%d\n",iter,best);
  return 0;
}
