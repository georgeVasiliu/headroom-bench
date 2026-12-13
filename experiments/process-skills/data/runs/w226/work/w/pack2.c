#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 25000
static int shp[8][7][2]; static int nsh=0;
static int pc[MAXP][7]; static int npl=0;
static int cstart[NC+1]; static int *clist=NULL;
static int zone[MAXP][40]; static int zoneN[MAXP];
static int occ[NC];
static int plof[400]; static int npc=0;
static int bestocc[NC]; static int bestpl[400]; static int bestn=0;
static unsigned long rngs=88172645463325252UL;
static inline unsigned long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long)n); }
static int zoneR=1;

static void add_shape(int c[7][2]){
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
  for(i=0;i<7;i++)for(j=i+1;j<7;j++)
    if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){
      int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}
  for(i=0;i<nsh;i++){ int s=1; for(j=0;j<7;j++) if(shp[i][j][0]!=c[j][0]||shp[i][j][1]!=c[j][1]) s=0;
    if(s) return; }
  for(j=0;j<7;j++){ shp[nsh][j][0]=c[j][0]; shp[nsh][j][1]=c[j][1]; } nsh++;
}
static void gen_shapes(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],t[7][2],i,k; memcpy(cur,base,sizeof(cur));
  for(k=0;k<4;k++){
    for(i=0;i<7;i++){ t[i][0]=cur[i][1]; t[i][1]=-cur[i][0]; } memcpy(cur,t,sizeof(cur)); add_shape(cur);
    for(i=0;i<7;i++){ t[i][0]=-cur[i][0]; t[i][1]=cur[i][1]; } add_shape(t);
  }
}
static void gen_places(){
  int s,i,dx,dy,w,h;
  for(s=0;s<nsh;s++){
    w=0;h=0; for(i=0;i<7;i++){ if(shp[s][i][0]>w)w=shp[s][i][0]; if(shp[s][i][1]>h)h=shp[s][i][1]; }
    for(dy=0;dy+h<N;dy++)for(dx=0;dx+w<N;dx++){
      for(i=0;i<7;i++) pc[npl][i]=(dy+shp[s][i][1])*N+(dx+shp[s][i][0]);
      /* zone: bbox expanded by 2 */
      zoneN[npl]=0;
      for(int yy=dy-2;yy<=dy+h+2;yy++)for(int xx=dx-2;xx<=dx+w+2;xx++)
        if(xx>=0&&xx<N&&yy>=0&&yy<N) zone[npl][zoneN[npl]++]=yy*N+xx;
      npl++;
    }
  }
  memset(cstart,0,sizeof(cstart));
  for(i=0;i<npl;i++)for(s=0;s<7;s++) cstart[pc[i][s]+1]++;
  for(i=0;i<NC;i++) cstart[i+1]+=cstart[i];
  clist=malloc(sizeof(int)*cstart[NC]);
  int *fill=malloc(sizeof(int)*NC); memcpy(fill,cstart,sizeof(int)*NC);
  for(i=0;i<npl;i++)for(s=0;s<7;s++) clist[fill[pc[i][s]]++]=i;
  free(fill);
}
static inline void put(int p){ int i; plof[npc]=p; for(i=0;i<7;i++) occ[pc[p][i]]=npc; npc++; }
static int hasfit(int c){
  for(int k=cstart[c];k<cstart[c+1];k++){
    int pi=clist[k]; int f=1;
    for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){f=0;break;}
    if(f) return 1;
  }
  return 0;
}
/* count dead free cells in zone of placement p */
static int cost_of(int p){
  int cost=0;
  for(int i=0;i<7;i++) occ[pc[p][i]]=10000;
  for(int z=0;z<zoneN[p];z++){
    int c=zone[p][z];
    if(occ[c]>=0) continue;
    /* limit to cells within chebyshev distance <= zoneR of piece */
    if(!hasfit(c)) cost++;
  }
  for(int i=0;i<7;i++) occ[pc[p][i]]=-1;
  return cost;
}
static int cand[200];
static int smart_fill(int *order,int n,int rndmode){
  int placed=0;
  for(int idx=0;idx<n;idx++){
    int c=order[idx]; if(occ[c]>=0) continue;
    int nc2=0;
    for(int k=cstart[c];k<cstart[c+1]&&nc2<200;k++){
      int pi=clist[k]; int f=1;
      for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){f=0;break;}
      if(f) cand[nc2++]=pi;
    }
    if(!nc2) continue;
    if(rndmode && rndi(100)<25){ put(cand[rndi(nc2)]); placed++; continue; }
    int bestc=1<<30, nbest=0, bsel=-1;
    for(int i=0;i<nc2;i++){
      int co=cost_of(cand[i]);
      if(co<bestc){ bestc=co; nbest=1; bsel=cand[i]; }
      else if(co==bestc){ nbest++; if(rndi(nbest)==0) bsel=cand[i]; }
    }
    put(bsel); placed++;
  }
  return placed;
}
static void save_best(const char*path){
  memcpy(bestocc,occ,sizeof(occ)); bestn=npc; memcpy(bestpl,plof,sizeof(int)*npc);
  FILE*f=fopen(path,"w");
  for(int i=0;i<npc;i++){ int p=plof[i];
    for(int s=0;s<7;s++) fprintf(f,"%d %d ",pc[p][s]%N,pc[p][s]/N); fprintf(f,"\n"); }
  fclose(f);
}
static int freels[NC]; static int nfree;
static void build_free(){ nfree=0; for(int i=0;i<NC;i++) if(occ[i]<0) freels[nfree++]=i; }
static int dfsBest,dfsSel[400],dfsSelN,dfsCur[400],dfsCurN; static long nodes,dfs_limit;
static void dfs(int remaining){
  if(nodes++>dfs_limit) return;
  if(dfsCurN>dfsBest){ dfsBest=dfsCurN; memcpy(dfsSel,dfsCur,sizeof(int)*dfsCurN); dfsSelN=dfsCurN; }
  if(dfsCurN+remaining/7<=dfsBest) return;
  int c=-1; for(int i=0;i<NC;i++) if(occ[i]<0){ c=i; break; }
  if(c<0) return;
  for(int k=cstart[c];k<cstart[c+1];k++){
    int pi=clist[k]; int ok=1;
    for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){ok=0;break;}
    if(!ok) continue;
    for(int s=0;s<7;s++) occ[pc[pi][s]]=npc;
    int myn=npc; npc++; dfsCur[dfsCurN++]=pi;
    dfs(remaining-7);
    dfsCurN--; npc=myn;
    for(int s=0;s<7;s++) occ[pc[pi][s]]=-1;
    if(nodes>dfs_limit) return;
  }
}
int main(int argc,char**argv){
  double tl1=argc>1?atof(argv[1]):10.0;
  double tl2=argc>2?atof(argv[2]):10.0;
  if(argc>3) rngs=(unsigned long)atol(argv[3])*2654435761UL+12345UL;
  gen_shapes(); gen_places();
  int *ord=malloc(sizeof(int)*NC); for(int i=0;i<NC;i++) ord[i]=i;
  clock_t t0=clock();
  memset(occ,-1,sizeof(occ));
  if(argc>4){ /* load solution */
    FILE*f=fopen(argv[4],"r"); int v[14];
    while(1){ int got=0; for(int i=0;i<14;i++) if(fscanf(f,"%d",&v[i])==1) got++; else break;
      if(got<14) break;
      int cs[7]; for(int i=0;i<7;i++) cs[i]=v[2*i+1]*N+v[2*i];
      /* find placement */
      int found=-1;
      for(int k=cstart[cs[0]];k<cstart[cs[0]+1];k++){ int pi=clist[k]; int ok=1;
        for(int s=0;s<7;s++){ int hit=0; for(int t=0;t<7;t++) if(pc[pi][s]==cs[t]) hit=1; if(!hit){ok=0;break;} }
        if(ok){ found=pi; break; } }
      if(found<0){ fprintf(stderr,"load fail\n"); exit(1); }
      put(found);
    }
    fclose(f); fprintf(stderr,"loaded %d\n",npc);
    save_best("/work/w/best.txt");
  } else {
  smart_fill(ord,NC,0);
  }
  fprintf(stderr,"first smart dive: %d\n",npc);
  save_best("/work/w/best.txt");
  int dives=1;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl1){
    dives++;
    memset(occ,-1,sizeof(occ)); npc=0;
    smart_fill(ord,NC,1);
    if(npc>bestn){ save_best("/work/w/best.txt"); fprintf(stderr,"dive %d -> %d\n",dives,npc); }
  }
  fprintf(stderr,"dives %d best %d\n",dives,bestn);
  /* LNS from best */
  memcpy(occ,bestocc,sizeof(occ)); npc=bestn; memcpy(plof,bestpl,sizeof(int)*npc);
  clock_t t1=clock();
  long iters=0;
  while((double)(clock()-t1)/CLOCKS_PER_SEC<tl2){
    iters++;
    int w,h,x0,y0; int r=rndi(100);
    build_free();
    if(r<55 && nfree>0){
      int c=freels[rndi(nfree)];
      w=6+rndi(11); h=6+rndi(11);
      x0=(c%N)-rndi(w); y0=(c/N)-rndi(h);
      if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w>N)x0=N-w; if(y0+h>N)y0=N-h;
    } else { w=6+rndi(11); h=6+rndi(11); x0=rndi(N-w+1); y0=rndi(N-h+1); }
    static char seen[400]; memset(seen,0,sizeof(seen));
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){ int p=occ[y*N+x]; if(p>=0) seen[p]=1; }
    static int savepl[400]; int saven=npc; memcpy(savepl,plof,sizeof(int)*saven);
    static int origocc[NC],origpl[400]; int origpln=npc;
    memcpy(origocc,occ,sizeof(occ)); memcpy(origpl,plof,sizeof(int)*npc);
    int oldn=npc;
    for(int i=0;i<NC;i++) occ[i]=-1; npc=0;
    for(int i=0;i<saven;i++) if(!seen[i]) { plof[npc]=savepl[i]; for(int s=0;s<7;s++) occ[pc[savepl[i]][s]]=npc; npc++; }
    int basen=npc;
    build_free();
    static int bocc[NC],bpl[400]; int bn; memcpy(bocc,occ,sizeof(occ)); bn=npc; memcpy(bpl,plof,sizeof(int)*bn);
    int bestlocal=-1,bln=0; static int beststate[NC],bestpll[400];
    int natt = nfree<=70?3:8;
    for(int a=0;a<natt;a++){
      memcpy(occ,bocc,sizeof(occ)); npc=bn; memcpy(plof,bpl,sizeof(int)*bn);
      build_free();
      int *o=malloc(sizeof(int)*nfree); memcpy(o,freels,sizeof(int)*nfree);
      if(nfree<160) smart_fill(o,nfree,1); else { /* cheap random greedy */
        for(int idx=0;idx<nfree;idx++){ int c=o[idx]; if(occ[c]>=0) continue;
          int aa=cstart[c],bb=cstart[c+1],nb=bb-aa; if(nb<=0) continue; int st=rndi(nb);
          for(int k=0;k<nb;k++){ int pi=clist[aa+((st+k)%nb)]; int ok=1;
            for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){ok=0;break;}
            if(ok){ put(pi); break; } } }
      }
      free(o);
      int gain=npc-bn;
      if(gain>bestlocal){ bestlocal=gain; bln=npc; memcpy(beststate,occ,sizeof(occ)); memcpy(bestpll,plof,sizeof(int)*npc); }
    }
    if(nfree<=64){
      memcpy(occ,bocc,sizeof(occ)); npc=bn; memcpy(plof,bpl,sizeof(int)*bn);
      dfs_limit = nfree<=40?300000:30000; dfsBest=0; dfsSelN=0; dfsCurN=0; nodes=0;
      dfs(nfree);
      if(dfsBest>bestlocal){
        memcpy(occ,bocc,sizeof(occ)); npc=bn; memcpy(plof,bpl,sizeof(int)*bn);
        for(int i=0;i<dfsSelN;i++) put(dfsSel[i]);
        bestlocal=dfsBest; bln=npc; memcpy(beststate,occ,sizeof(occ)); memcpy(bestpll,plof,sizeof(int)*npc);
      }
    }
    /* accept if not worse */
    memcpy(occ,beststate,sizeof(occ)); npc=bln; memcpy(plof,bestpll,sizeof(int)*npc);
    if(npc<oldn){ memcpy(occ,origocc,sizeof(occ)); npc=origpln; memcpy(plof,origpl,sizeof(int)*origpln); }
    if(npc>bestn){ bestn=npc; save_best("/work/w/best.txt"); fprintf(stderr,"lns %ld -> %d\n",iters,npc); }
  }
  fprintf(stderr,"done iters %ld best %d\n",iters,bestn);
  return 0;
}
