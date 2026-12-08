#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,NN;
static int SH[8][7][2], nsh=0;
static int npl=0; static unsigned short cells[20000][7];
static int cS[2000], cP[40000];
static unsigned char occ[2000];
static int best=0, curn=0, curnlist[400];
static long nodes=0, budget=0; static clock_t t0;
static int firstfree(int start,int*fw){
  for(int i=start;i<NN;i++) if(!occ[i]) return i;
  return -1;
}
static void dfs(int pieces,int freew,int start){
  if(++nodes>budget) return;
  int c=firstfree(start,0);
  if(c<0){ if(pieces>best) best=pieces; return; }
  if(pieces+freew/7<=best) return;
  for(int q=cS[c];q<cS[c+1];q++){
    int p=cP[q]; int ok=1;
    for(int k=0;k<7;k++) if(occ[cells[p][k]]){ok=0;break;}
    if(!ok) continue;
    for(int k=0;k<7;k++) occ[cells[p][k]]=1;
    dfs(pieces+1,freew-7,c+1);
    for(int k=0;k<7;k++) occ[cells[p][k]]=0;
    if(nodes>budget) return;
  }
  occ[c]=2; dfs(pieces,freew-1,c+1); occ[c]=0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);budget=atol(argv[3]);
  NN=W*H;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int gens[8][7][2]; int ngen=0; int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){ for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    for(int rf=0;rf<2;rf++){ for(int i=0;i<7;i++){gens[ngen][i][0]=cur[i][0];gens[ngen][i][1]=rf?-cur[i][1]:cur[i][1];} ngen++; } }
  for(int g=0;g<ngen;g++){
    int mnx=1000,mny=1000;
    for(int i=0;i<7;i++){if(gens[g][i][0]<mnx)mnx=gens[g][i][0];if(gens[g][i][1]<mny)mny=gens[g][i][1];}
    int c[7][2]; for(int i=0;i<7;i++){c[i][0]=gens[g][i][0]-mnx;c[i][1]=gens[g][i][1]-mny;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}
    int dup=0; for(int s=0;s<nsh;s++){int eq=1;for(int i=0;i<7;i++)if(SH[s][i][0]!=c[i][0]||SH[s][i][1]!=c[i][1]){eq=0;break;}if(eq){dup=1;break;}}
    if(!dup){for(int i=0;i<7;i++){SH[nsh][i][0]=c[i][0];SH[nsh][i][1]=c[i][1];}nsh++;}
  }
  for(int s=0;s<nsh;s++){
    int bw=0,bh=0;
    for(int i=0;i<7;i++){if(SH[s][i][0]+1>bw)bw=SH[s][i][0]+1;if(SH[s][i][1]+1>bh)bh=SH[s][i][1]+1;}
    for(int oy=0;oy+bh<=H;oy++)for(int ox=0;ox+bw<=W;ox++){
      int p=npl++;
      for(int i=0;i<7;i++) cells[p][i]=(unsigned short)((SH[s][i][0]+ox)*H+(SH[s][i][1]+oy));
    }
  }
  int cc[2000]; memset(cc,0,sizeof(cc));
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) cc[cells[p][i]]++;
  int tot=0; for(int c=0;c<NN;c++){cS[c]=tot;tot+=cc[c];} cS[NN]=tot;
  int pos[2000]; memcpy(pos,cS,sizeof(pos));
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) cP[pos[cells[p][i]]++]=(short)p;
  t0=clock();
  dfs(0,NN,0);
  printf("%dx%d  ub %d  best %d  nodes %ld  time %.2f %s\n",W,H,NN/7,best,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC, nodes>budget?"ABORT":"");
  return 0;
}
