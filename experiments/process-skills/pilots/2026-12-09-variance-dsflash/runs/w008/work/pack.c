#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
int shapes[8][7][2]; int ns=0;
int pl[20000][10];      // placements as cell indices
int np=0;
int pcov[NC][400]; int ncov[NC]; // placement ids covering cell
int grid[NC];
int cur[2000][3]; int ncur=0; // orient, ox, oy
int best[2000][3]; int nbest=0;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n);}
void buildshapes(){
 int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int c[7][2]; memcpy(c,P,sizeof(P));
 for(int r=0;r<4;r++){
  for(int i=0;i<7;i++){int x=c[i][0],y=c[i][1];c[i][0]=y;c[i][1]=-x;}
  for(int m=0;m<2;m++){
   int t[7][2]; int mx=99,my=99;
   for(int i=0;i<7;i++){t[i][0]=m?-c[i][0]:c[i][0];t[i][1]=c[i][1];if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
   for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
   int dup=0;
   for(int k=0;k<ns&&!dup;k++){int same=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(shapes[k][j][0]==t[i][0]&&shapes[k][j][1]==t[i][1]){f=1;break;}if(!f){same=0;break;}}if(same)dup=1;}
   if(!dup){for(int i=0;i<7;i++){shapes[ns][i][0]=t[i][0];shapes[ns][i][1]=t[i][1];}ns++;}
  }
 }
}
void buildplacements(){
 for(int s=0;s<ns;s++){
  int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
  for(int ox=0;ox+w<N;ox++)for(int oy=0;oy+h<N;oy++){
   int ok=1; int cells[7];
   for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1];cells[i]=y*N+x;}
   pl[np][0]=s;pl[np][1]=ox;pl[np][2]=oy;
   for(int i=0;i<7;i++){pl[np][3+i]=cells[i];}
   for(int i=0;i<7;i++){pcov[cells[i]][ncov[cells[i]]++]=np;}
   np++;
  }
 }
}
int main(int argc,char**argv){
 double tl=atof(argv[1]);
 rs = argc>2? strtoull(argv[2],0,10):88172645463325252ULL;
 buildshapes(); buildplacements();
 fprintf(stderr,"ns=%d np=%d\n",ns,np);
 int ord[NC]; for(int i=0;i<NC;i++)ord[i]=i;
 int bestn=0; long long iter=0;
 clock_t t0=clock();
 while(1){
  iter++;
  if((iter&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
  // random order of cells
  for(int i=NC-1;i>0;i--){int j=rndint(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
  memset(grid,0,sizeof(grid)); ncur=0;
  for(int k=0;k<NC;k++){
   int c=ord[k]; if(grid[c])continue;
   int nc=ncov[c];
   int st=rndint(nc>0?nc:1);
   int placed=0;
   for(int z=0;z<nc;z++){
    int p=pcov[c][(st+z)%nc];
    int ok=1;
    for(int i=3;i<10;i++) if(grid[pl[p][i]]){ok=0;break;}
    if(ok){
     for(int i=3;i<10;i++)grid[pl[p][i]]=1;
     cur[ncur][0]=pl[p][0];cur[ncur][1]=pl[p][1];cur[ncur][2]=pl[p][2];ncur++;
     placed=1;break;
    }
   }
   (void)placed;
  }
  if(ncur>bestn){bestn=ncur;memcpy(best,cur,sizeof(int)*3*ncur);nbest=ncur;
    fprintf(stderr,"iter %lld best %d\n",iter,bestn);
    FILE*f=fopen("best.txt","w");for(int i=0;i<nbest;i++)fprintf(f,"%d %d %d\n",best[i][0],best[i][1],best[i][2]);fclose(f);
  }
 }
 fprintf(stderr,"done iters=%lld best=%d\n",iter,bestn);
 return 0;
}
