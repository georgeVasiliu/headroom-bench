#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NC (NX*NY)
int nb[NC][4];
int h[NC];
int cc[NC];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

int cellcost(int c){
  int c3=0,c6=0,c45=0,o=0;
  for(int i=0;i<4;i++){ int d=(h[nb[c][i]]-h[c]+9)%9;
    if(d==3)c3++; else if(d==6)c6++; else if(d==4||d==5)c45++; else o++; }
  int a=c3-1; if(a<0)a=-a; int b=c6-1; if(b<0)b=-b; int e=c45-2; if(e<0)e=-e;
  return a+b+e+2*o;
}
int total(void){ int s=0; for(int c=0;c<NC;c++) s+=cellcost(c); return s; }
void upd(int c){ cc[c]=cellcost(c); }

int main(int argc,char**argv){
  double TL = argc>1? atof(argv[1]):10.0;
  if(argc>2) rs=strtoull(argv[2],0,10);
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){
    int c=x*NY+y;
    nb[c][0]=((x+1)%NX)*NY+y;
    nb[c][1]=((x+NX-1)%NX)*NY+y;
    nb[c][2]=x*NY+((y+1)%NY);
    nb[c][3]=x*NY+((y+NY-1)%NY);
  }
  clock_t t0=clock();
  long long restarts=0;
  int found=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC < TL && !found){
    restarts++;
    for(int c=0;c<NC;c++) h[c]=rnd(9);
    for(int c=0;c<NC;c++) upd(c);
    int cost=total();
    for(int it=0; it<400000 && cost>0; it++){
      int bad[NC],nbad=0;
      for(int c=0;c<NC;c++) if(cc[c]>0) bad[nbad++]=c;
      if(!nbad) break;
      int c=bad[rnd(nbad)];
      int bestv=-1,bestc=1<<30,ties[9],nt=0;
      int oldv=h[c];
      for(int v=0;v<9;v++){
        if(v==oldv){ continue; }
        h[c]=v;
        int s=cellcost(c);
        for(int i=0;i<4;i++) s+=cellcost(nb[c][i]);
        h[c]=oldv;
        if(s<bestc){ bestc=s; ties[0]=v; nt=1; }
        else if(s==bestc) ties[nt++]=v;
      }
      /* also consider staying (s0) */
      int s0=cellcost(c); for(int i=0;i<4;i++) s0+=cellcost(nb[c][i]);
      int nv;
      if(nt==0 || bestc>s0){ if(rnd(100)<20){ nv=rnd(9);} else continue; }
      else if(bestc==s0){ if(rnd(100)<50) nv=ties[rnd(nt)]; else continue; }
      else nv = (rnd(100)<8)? rnd(9) : ties[rnd(nt)];
      h[c]=nv;
      upd(c); for(int i=0;i<4;i++) upd(nb[c][i]);
      cost=total();
    }
    if(cost==0) found=1;
  }
  fprintf(stderr,"restarts=%lld found=%d\n",restarts,found);
  if(!found) return 1;
  /* build graph on 224 vertices: vid = c*9+z for z in h..h+3 */
  static int adj[NC*9][2]; static int deg[NC*9];
  memset(deg,0,sizeof deg);
  #define VID(c,z) ((c)*9+(z))
  for(int c=0;c<NC;c++){
    for(int k=0;k<3;k++){ int z=(h[c]+k)%9, z2=(h[c]+k+1)%9;
      int a=VID(c,z),b=VID(c,z2);
      adj[a][deg[a]++]=b; adj[b][deg[b]++]=a; }
    /* external: neighbor with d==3 -> at top z=h+3 ; d==6 -> at bottom z=h */
    for(int i=0;i<4;i++){
      int c2=nb[c][i]; int d=(h[c2]-h[c]+9)%9;
      if(d==3){ int z=(h[c]+3)%9; int a=VID(c,z),b=VID(c2,z); if(c<c2){ adj[a][deg[a]++]=b; adj[b][deg[b]++]=a; } }
      else if(d==6){ int z=h[c]; int a=VID(c,z),b=VID(c2,z); if(c<c2){ adj[a][deg[a]++]=b; adj[b][deg[b]++]=a; } }
    }
  }
  for(int v=0;v<NC*9;v++) if(deg[v]!=0 && deg[v]!=2){ fprintf(stderr,"bad deg %d\n",deg[v]); return 1; }
  /* find cycles */
  static int seen[NC*9]; memset(seen,0,sizeof seen);
  int bestlen=0; static int bestcyc[NC*9]; 
  for(int s=0;s<NC*9;s++){
    if(deg[s]==0||seen[s]) continue;
    static int cyc[NC*9]; int L=0;
    int prev=-1,cur=s;
    while(1){
      cyc[L++]=cur; seen[cur]=1;
      int nx=adj[cur][0]; if(nx==prev) nx=adj[cur][1];
      prev=cur; cur=nx;
      if(cur==s) break;
      if(seen[cur]){ L=-1; break; }
    }
    if(L>bestlen){ bestlen=L; memcpy(bestcyc,cyc,sizeof(int)*L); }
  }
  fprintf(stderr,"cycles: best=%d of %d\n",bestlen,NC*4);
  /* output path = cycle minus last vertex */
  FILE*f=fopen("/work/sol_cyc.txt","w");
  for(int i=0;i<bestlen-1;i++){ int v=bestcyc[i]; int c=v/9,z=v%9; int x=c/NY,y=c%NY; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  printf("cycpath=%d\n",bestlen-1);
  return 0;
}
