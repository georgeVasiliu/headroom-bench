#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef N
#define N 47
#endif
#define NC (N*N)
int W=N,H=N;
int S[8][7][2]; int nsh=0;
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
void addshape(int c[7][2]){int o[7][2];norm(c,o);int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=S[i][j][0]*100+S[i][j][1];int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0;if(eq)return;}
 for(i=0;i<7;i++){S[nsh][i][0]=a[i]/100;S[nsh][i][1]=a[i]%100;}nsh++;}

int *pcells; int np=0; int cap=30000;
int *cpstart, *cplist;
int *cnt,*overlap; char *covered;
int solp[400]; int nsolp=0;
long long nodes=0, nodelimit=0;
int skipped=0, skipbudget=1;
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}

static inline void doplace(int p){
 for(int i=0;i<7;i++){int c=pcells[p*7+i];covered[c]=1;
   for(int q=cpstart[c];q<cpstart[c+1];q++){int pp=cplist[q];
     if(overlap[pp]++==0){ for(int j=0;j<7;j++) cnt[pcells[pp*7+j]]--; }
   }
 }
}
static inline void undoplace(int p){
 for(int i=0;i<7;i++){int c=pcells[p*7+i];covered[c]=0;
   for(int q=cpstart[c];q<cpstart[c+1];q++){int pp=cplist[q];
     if(--overlap[pp]==0){ for(int j=0;j<7;j++) cnt[pcells[pp*7+j]]++; }
   }
 }
}
int rec(){
 nodes++;
 if(nodes>nodelimit) return -1;
 int beste=-1,bc=1<<30;
 for(int e=0;e<NC;e++){
   if(((e%W)+(e/W))&1) continue;
   if(covered[e]) continue;
   int c=cnt[e];
   if(c<bc){bc=c;beste=e;if(c==0)break;}
 }
 if(beste<0) return 1;
 if(bc==0){
   if(skipped<skipbudget){ skipped++; covered[beste]=1; int r=rec(); if(r==1)return 1; covered[beste]=0; skipped--; if(r==-1)return -1;}
   return 0;
 }
 int start=cpstart[beste], end=cpstart[beste+1];
 int idx[600]; int n=0;
 for(int i=start;i<end;i++){int p=cplist[i]; if(overlap[p]==0) idx[n++]=p;}
 for(int i=n-1;i>0;i--){int j=(int)(xr()%(unsigned)(i+1));int t=idx[i];idx[i]=idx[j];idx[j]=t;}
 for(int t=0;t<n;t++){
   int p=idx[t]; if(overlap[p])continue;
   doplace(p); solp[nsolp++]=p;
   int r=rec();
   if(r==1) return 1;
   nsolp--; undoplace(p);
   if(r==-1) return -1;
 }
 return 0;
}
int main(int argc,char**argv){
 int ex=-1; long long lim=2000000;
 if(argc>1) ex=atoi(argv[1]); if(argc>2) lim=atoll(argv[2]); if(argc>3) rngstate=strtoull(argv[3],0,10)*2654435761ULL+12345;
 nodelimit=lim;
 int c[7][2];for(int i=0;i<7;i++){c[i][0]=piece[i][0];c[i][1]=piece[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){int t=c[i][0];c[i][0]=c[i][1];c[i][1]=-t;}addshape(c);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}
 pcells=malloc(sizeof(int)*7*cap);
 for(int s=0;s<nsh;s++)for(int y=0;y<H;y++)for(int x=0;x<W;x++){
   int ok=1; int tmp[7];
   for(int i=0;i<7;i++){int nx=x+S[s][i][0],ny=y+S[s][i][1];if(nx>=W||ny>=H){ok=0;break;}tmp[i]=ny*W+nx;}
   if(!ok)continue;
   for(int i=0;i<7;i++)pcells[np*7+i]=tmp[i];
   np++;
 }
 int *deg=calloc(NC+1,sizeof(int));
 for(int p=0;p<np;p++)for(int i=0;i<7;i++)deg[pcells[p*7+i]]++;
 cpstart=malloc(sizeof(int)*(NC+1)); cpstart[0]=0;
 for(int i=0;i<NC;i++)cpstart[i+1]=cpstart[i]+deg[i];
 cplist=malloc(sizeof(int)*cpstart[NC]);
 int *fill=calloc(NC,sizeof(int));
 for(int p=0;p<np;p++)for(int i=0;i<7;i++){int c=pcells[p*7+i];cplist[cpstart[c]+fill[c]++]=p;}
 cnt=malloc(sizeof(int)*NC); overlap=calloc(np,sizeof(int)); covered=calloc(NC,1);
 for(int i=0;i<NC;i++)cnt[i]=deg[i];
 if(ex>=0){covered[ex]=1;skipped=1;}
 clock_t t0=clock();
 int ok=rec();
 printf("%s pieces=%d nodes=%lld time=%.2f\n",ok==1?"FOUND":(ok==-1?"LIMIT":"FAIL"),nsolp,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
 if(ok==1){
   FILE*f=fopen("sol.txt","w");
   for(int i=0;i<nsolp;i++){for(int j=0;j<7;j++){int cc=pcells[solp[i]*7+j];fprintf(f,"%d %d ",cc%W,cc/W);}fprintf(f,"\n");}
   fclose(f);
 }
 return 0;
}
