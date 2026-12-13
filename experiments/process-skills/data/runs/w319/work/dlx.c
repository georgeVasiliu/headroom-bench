#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXROWS 20000
#define MAXNODES (MAXROWS*7+NC+10)
typedef struct{int L,R,U,D,C;} Node;
Node nd[MAXNODES];int ncnt;
int colsize[NC+1];
int rowcell[MAXROWS][7];
int rowid_of_node[MAXNODES];
int solrows[400],nsolrows;
int holes;
int found=0;
unsigned long long nodes=0, limitnodes=200000000ULL;
int best=0;
FILE*out;
void cover(int c){
 int i,j;
 nd[nd[c].R].L=nd[c].L; nd[nd[c].L].R=nd[c].R;
 for(i=nd[c].D;i!=c;i=nd[i].D){
   for(j=nd[i].R;j!=i;j=nd[j].R){
     nd[nd[j].D].U=nd[j].U; nd[nd[j].U].D=nd[j].D; colsize[nd[j].C]--;
   }
 }
}
void uncover(int c){
 int i,j;
 for(i=nd[c].U;i!=c;i=nd[i].U){
   for(j=nd[i].L;j!=i;j=nd[j].L){
     colsize[nd[j].C]++; nd[nd[j].D].U=j; nd[nd[j].U].D=j;
   }
 }
 nd[nd[c].R].L=c; nd[nd[c].L].R=c;
}
int choose_col(){
 int bestc=-1,bs=1<<30;
 for(int c=nd[0].R;c!=0;c=nd[c].R){
   int s=colsize[c];
   if(s<bs){bs=s;bestc=c;if(s==0)break;}
 }
 return bestc;
}
void save_solution(){
 int k=0;
 for(int i=0;i<nsolrows;i++){int r=solrows[i];for(int j=0;j<7;j++){int c=rowcell[r][j];fprintf(out,"%d %d ",c/N,c%N);}fprintf(out,"\n");k++;}
 fflush(out);
 found=1;
}
int rec(){
 nodes++;
 if(nodes>limitnodes)return 0;
 if(nd[0].R==0){
   // all columns removed
   if(holes==4){save_solution();return 1;}
   return 0;
 }
 int c=choose_col();
 if(c<0)return 0;
 if(colsize[c]==0){
   if(holes<4){holes++;cover(c);if(rec())return 1;uncover(c);holes--;}
   return 0;
 }
 // row branches
 // random-ish: iterate from D
 for(int i=nd[c].D;i!=c;i=nd[i].D){
   int r=rowid_of_node[i];
   int j;
   for(j=nd[i].R;j!=i;j=nd[j].R)cover(nd[j].C);
   cover(c);
   solrows[nsolrows++]=r;
   if(rec())return 1;
   nsolrows--;
   uncover(c);
   for(j=nd[i].L;j!=i;j=nd[j].L)uncover(nd[j].C);
   if(nodes>limitnodes)return 0;
 }
 // hole branch after trying rows
 if(holes<4){
   holes++;cover(c);if(rec())return 1;uncover(c);holes--;
 }
 return 0;
}
void init(){
 ncnt=0;
 // root = 0
 nd[0].L=nd[0].R=0;
 // columns 1..NC
 for(int c=1;c<=NC;c++){nd[c].C=c;nd[c].L=c-1;nd[c].R=nd[c-1].R;nd[c-1].R=c;nd[c].U=nd[c].D=c;colsize[c]=0;}
 nd[0].L=NC;
 // build rows in random order
 int nrows=0;
 int sh[8][7][2],nsh=0;
 int p[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=p[i][0];cur[i][1]=p[i][1];}
 // get shapes with dedup
 for(int r=0;r<4;r++){
   for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
   int cand[2][7][2];
   for(int i=0;i<7;i++){cand[0][i][0]=cur[i][0];cand[0][i][1]=cur[i][1];cand[1][i][0]=-cur[i][0];cand[1][i][1]=cur[i][1];}
   for(int q=0;q<2;q++){
     int mx=99,my=99;for(int i=0;i<7;i++){if(cand[q][i][0]<mx)mx=cand[q][i][0];if(cand[q][i][1]<my)my=cand[q][i][1];}
     int s[7][2];for(int i=0;i<7;i++){s[i][0]=cand[q][i][0]-mx;s[i][1]=cand[q][i][1]-my;}
     int dup=0;for(int z=0;z<nsh;z++){int same=1;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){} // compare sorted? shapes are generated in same order? use set
     }
     // simple: store and dedup by sorting cells
     int t[7][2];for(int i=0;i<7;i++){t[i][0]=s[i][0];t[i][1]=s[i][1];}
     for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0];t[i][0]=t[j][0];t[j][0]=a;a=t[i][1];t[i][1]=t[j][1];t[j][1]=a;}
     for(int z=0;z<nsh;z++){int same=1;for(int i=0;i<7;i++)if(sh[z][i][0]!=t[i][0]||sh[z][i][1]!=t[i][1]){same=0;break;}if(same){dup=1;break;}}
     if(!dup){for(int i=0;i<7;i++){sh[nsh][i][0]=t[i][0];sh[nsh][i][1]=t[i][1];}nsh++;}
   }
 }
 // generate placements into temp array
 static int pcells[20000][7];int np=0;
 for(int si=0;si<nsh;si++){
   int sw=0,shh=0;for(int i=0;i<7;i++){if(sh[si][i][0]+1>sw)sw=sh[si][i][0]+1;if(sh[si][i][1]+1>shh)shh=sh[si][i][1]+1;}
   for(int dx=0;dx+sw<=N;dx++)for(int dy=0;dy+shh<=N;dy++){
     for(int i=0;i<7;i++)pcells[np][i]=(sh[si][i][0]+dx)*N+(sh[si][i][1]+dy);
     np++;
   }
 }
 // shuffle row order
 int *perm=malloc(np*sizeof(int));for(int i=0;i<np;i++)perm[i]=i;
 for(int i=np-1;i>0;i--){int j=rand()%(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
 for(int pi=0;pi<np;pi++){
   int r=perm[pi];
   int first=-1,last=-1;
   for(int j=0;j<7;j++){
     int c=pcells[r][j]+1;
     rowcell[r][j]=pcells[r][j];
     int n=++ncnt;
     nd[n].C=c;nd[n].U=nd[c].U;nd[n].D=c;nd[nd[c].U].D=n;nd[c].U=n;
     if(first<0){first=n;nd[n].L=n;nd[n].R=n;}else{nd[n].L=last;nd[n].R=first;nd[last].R=n;nd[first].L=n;}
     last=n;rowid_of_node[n]=r;colsize[c]++;
   }
 }
 free(perm);
 fprintf(stderr,"rows=%d nodes=%d\n",np,ncnt);
}
int main(int argc,char**argv){
 unsigned seed=argc>1?atoi(argv[1]):12345;
 srand(seed);
 out=fopen("/work/best.txt","w");
 init();
 int r=rec();
 fprintf(stderr,"found=%d nodes=%llu holes=%d pieces=%d\n",r,nodes,holes,nsolrows);
 if(!r){fprintf(out,"");}
 fclose(out);
 return 0;
}
