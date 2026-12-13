#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define NB 47
#define NC (NB*NB)
int W=NB,H=NB;
int shapes[8][7][2];
int ns=8;
/* placements */
int *pcells;   /* npl*7 */
int npl=0;
int plstart[NC+1];
int *plist;    /* for each cell, list of placements */
int occ[NC];
int cnt[NC];
char valid[20000];
int hole[NC];
int nplaced;
unsigned long long rng;
static inline unsigned long long rnd(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
void build(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; ns=0;
  for(int r=0;r<4;r++)for(int refl=0;refl<2;refl++){
    int cur[7][2];
    for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
      for(int k=0;k<r;k++){int t=x;x=y;y=-t;}
      if(refl)x=-x;cur[i][0]=x;cur[i][1]=y;}
    int mx=100,mn=100;for(int i=0;i<7;i++){if(cur[i][0]<mx)mx=cur[i][0];if(cur[i][1]<mn)mn=cur[i][1];}
    int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][0]-mx;n2[i][1]=cur[i][1]-mn;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(n2[j][0]<n2[i][0]||(n2[j][0]==n2[i][0]&&n2[j][1]<n2[i][1])){int a=n2[i][0],b=n2[i][1];n2[i][0]=n2[j][0];n2[i][1]=n2[j][1];n2[j][0]=a;n2[j][1]=b;}
    int dup=0;for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=n2[i][0]||seen[s][i][1]!=n2[i][1]){same=0;break;}if(same){dup=1;break;}}
    if(!dup){memcpy(seen[ns],n2,sizeof(n2));ns++;}
  }
  for(int s=0;s<ns;s++)for(int i=0;i<7;i++){shapes[s][i][0]=seen[s][i][0];shapes[s][i][1]=seen[s][i][1];}
}
int cntcell[NC];
void genplacements(void){
  pcells=malloc(sizeof(int)*7*20000);
  /* count incidences */
  memset(cntcell,0,sizeof(cntcell));
  int tmp[20000*7];
  npl=0;
  for(int s=0;s<ns;s++){
    int bw=0,bh=0;for(int i=0;i<7;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}
    for(int oy=0;oy+bh<H;oy++)for(int ox=0;ox+bw<W;ox++){
      for(int i=0;i<7;i++)tmp[npl*7+i]=(oy+shapes[s][i][1])*W+(ox+shapes[s][i][0]);
      for(int i=0;i<7;i++)cntcell[tmp[npl*7+i]]++;
      npl++;
    }
  }
  memcpy(pcells,tmp,sizeof(int)*7*npl);
  plstart[0]=0;for(int c=0;c<NC;c++)plstart[c+1]=plstart[c]+cntcell[c];
  plist=malloc(sizeof(int)*plstart[NC]);
  int *fill=malloc(sizeof(int)*NC);memset(fill,0,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=pcells[p*7+i];plist[plstart[c]+fill[c]++]=p;}
  free(fill);
}
int sol[400][7];
int bestholes=100000;
int bestsol[400][7];
int bestn=0;
void run(int seed,int mode){
  rng=seed*2654435761ULL+12345;
  memset(occ,0,sizeof(occ));memset(hole,0,sizeof(hole));
  for(int p=0;p<npl;p++)valid[p]=1;
  for(int c=0;c<NC;c++)cnt[c]=cntcell[c];
  nplaced=0;
  int empty=NC;
  while(empty>0){
    /* find min cnt among empty non-hole cells */
    int mc=1000000,bestcell=-1,ties=0;
    for(int c=0;c<NC;c++) if(!occ[c]&&!hole[c]){
      if(cnt[c]<mc){mc=cnt[c];bestcell=c;ties=1;}
      else if(cnt[c]==mc){ties++; if((rnd()%ties)==0) bestcell=c;}
    }
    if(bestcell<0)break;
    if(mc==0){ hole[bestcell]=1; empty--; continue; }
    /* choose a random valid placement covering bestcell */
    int s=plstart[bestcell],e=plstart[bestcell+1];
    int chosen=-1,nt=0;
    for(int k=s;k<e;k++){int p=plist[k]; if(valid[p]){nt++; if((rnd()%nt)==0)chosen=p;}}
    if(chosen<0){hole[bestcell]=1;empty--;continue;}
    for(int i=0;i<7;i++){sol[nplaced][i]=pcells[chosen*7+i];}
    nplaced++;
    for(int i=0;i<7;i++){
      int c=pcells[chosen*7+i];occ[c]=1;empty--;
      for(int k=plstart[c];k<plstart[c+1];k++){int q=plist[k];
        if(valid[q]){valid[q]=0;
          for(int j=0;j<7;j++)cnt[pcells[q*7+j]]--;
        }
      }
    }
  }
  int holes=0;for(int c=0;c<NC;c++)if(!occ[c])holes++;
  if(holes<bestholes){bestholes=holes;bestn=nplaced;memcpy(bestsol,sol,sizeof(int)*7*nplaced);
    printf("holes=%d pieces=%d\n",holes,nplaced);fflush(stdout);}
}
int main(int argc,char**argv){
  build();genplacements();
  printf("npl=%d\n",npl);
  int nrestarts=argc>1?atoi(argv[1]):1000;
  for(int i=0;i<nrestarts;i++){ run(i+1,0); }
  printf("BEST holes=%d pieces=%d\n",bestholes,bestn);
  /* write solution */
  FILE*f=fopen("/work/sol_greedy.txt","w");
  for(int i=0;i<bestn;i++){for(int j=0;j<7;j++){fprintf(f,"%d %d ",bestsol[i][j]%W,bestsol[i][j]/W);}fprintf(f,"\n");}
  fclose(f);
  return 0;
}
