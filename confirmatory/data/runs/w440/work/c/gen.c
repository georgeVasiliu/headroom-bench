#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int N;
#define MAXCELLS 5000
#define MAXP 40000
#define MAXL 90
static int nP=0;
static int rcx[MAXP][7], rcy[MAXP][7];
static int cellCnt[MAXCELLS];
static int cellRows[MAXCELLS][MAXL];
static signed char st[MAXCELLS];
static char rowUsed[MAXP];
static int solRows[2000], nSol=0, maxDepth=0;
static long long nodes=0, nodeLimit=0;
static int skipBudget=4, skipsUsed=0, TARGET=315;
static int availCount(int c){
  int k=0;
  for(int i=0;i<cellCnt[c];i++){
    int r=cellRows[c][i]; if(rowUsed[r]) continue;
    int ok=1; for(int j=0;j<7;j++){ if(st[rcx[r][j]*N+rcy[r][j]]){ok=0;break;} }
    if(ok)k++;
  }
  return k;
}
static int search(void){
  if(nSol>maxDepth)maxDepth=nSol;
  if(nSol==TARGET) return 1;
  if((++nodes)>nodeLimit) return -1;
  int best=-1,bestk=100000;
  for(int c=0;c<N*N;c++){
    if(st[c]) continue;
    int k=availCount(c);
    if(k<bestk){bestk=k;best=c; if(k<=1)break;}
  }
  if(best<0) return 0;
  if(bestk==0){
    if(skipsUsed>=skipBudget) return 0;
    st[best]=2; skipsUsed++;
    int r=search();
    st[best]=0; skipsUsed--;
    return r;
  }
  for(int i=0;i<cellCnt[best];i++){
    int r=cellRows[best][i];
    if(rowUsed[r])continue;
    int ok=1; for(int j=0;j<7;j++) if(st[rcx[r][j]*N+rcy[r][j]]){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++) st[rcx[r][j]*N+rcy[r][j]]=1;
    rowUsed[r]=1; solRows[nSol++]=r;
    int res=search();
    if(res!=0) return res;
    nSol--; rowUsed[r]=0;
    for(int j=0;j<7;j++) st[rcx[r][j]*N+rcy[r][j]]=0;
  }
  if(skipsUsed<skipBudget){
    st[best]=2; skipsUsed++;
    int r=search();
    st[best]=0; skipsUsed--;
    return r;
  }
  return 0;
}
static void normshape(int cells[7][2], int out[7][2]){
  int mx=1000000,my=1000000;
  for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=cells[i][0]-mx; out[i][1]=cells[i][1]-my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}
}
static int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1;}
int main(int argc,char**argv){
  N=atoi(argv[1]); TARGET=atoi(argv[2]); skipBudget=atoi(argv[3]); nodeLimit=atoll(argv[4]);
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int ns=0;
  int cur[7][2]; memcpy(cur,base,sizeof(cur));
  for(int rot=0;rot<4;rot++){
    int t[7][2];
    for(int i=0;i<7;i++){ t[i][0]=cur[i][1]; t[i][1]=-cur[i][0]; }
    memcpy(cur,t,sizeof(cur));
    int n1[7][2],n2[7][2];
    normshape(cur,n1);
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}
    normshape(m,n2);
    int f=0; for(int s=0;s<ns;s++) if(same(shapes[s],n1)) f=1;
    if(!f) memcpy(shapes[ns++],n1,sizeof(n1));
    f=0; for(int s=0;s<ns;s++) if(same(shapes[s],n2)) f=1;
    if(!f) memcpy(shapes[ns++],n2,sizeof(n2));
  }
  for(int s=0;s<ns;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
    for(int dx=0;dx+mx<N;dx++)for(int dy=0;dy+my<N;dy++){
      int id=nP++;
      for(int i=0;i<7;i++){ rcx[id][i]=shapes[s][i][0]+dx; rcy[id][i]=shapes[s][i][1]+dy; }
      for(int i=0;i<7;i++){ int c=rcx[id][i]*N+rcy[id][i]; cellRows[c][cellCnt[c]++]=id; }
    }
  }
  int r=search();
  fprintf(stderr,"N=%d T=%d S=%d result=%d nodes=%lld pieces=%d maxDepth=%d\n",N,TARGET,skipBudget,r,nodes,nSol,maxDepth);
  if(r==1){ FILE*f=fopen("/work/found.txt","w"); for(int i=0;i<nSol;i++){int q=solRows[i]; for(int j=0;j<7;j++) fprintf(f,"%d %d ",rcx[q][j],rcy[q][j]); fprintf(f,"\n");} fclose(f);}
  return 0;
}
