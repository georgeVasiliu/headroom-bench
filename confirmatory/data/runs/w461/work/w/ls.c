#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
int W=N,H=N;
int S[8][7][2]; int nsh=0;
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
void addshape(int c[7][2]){int o[7][2];norm(c,o);int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=S[i][j][0]*100+S[i][j][1];int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0;if(eq)return;}
 for(i=0;i<7;i++){S[nsh][i][0]=a[i]/100;S[nsh][i][1]=a[i]%100;}nsh++;}
int *pc; int np=0; int cap=20000;
int *cpstart,*cplist;
char *feas; int *cnt; char *occ;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}
int placed[400]; int nplaced=0;
int cellPiece[NC];
// recompute feas/cnt from occ
void rebuild(){
 for(int p=0;p<np;p++){
   int ok=1; for(int i=0;i<7;i++) if(occ[pc[p*7+i]]){ok=0;break;}
   feas[p]=ok;
 }
 for(int c=0;c<NC;c++)cnt[c]=0;
 for(int p=0;p<np;p++) if(feas[p]) for(int i=0;i<7;i++) cnt[pc[p*7+i]]++;
}
void doplace(int p){
 for(int i=0;i<7;i++){int c=pc[p*7+i];occ[c]=1;cellPiece[c]=nplaced;
   for(int q=cpstart[c];q<cpstart[c+1];q++){int pp=cplist[q]; if(feas[pp]){feas[pp]=0; for(int j=0;j<7;j++)cnt[pc[pp*7+j]]--;} }
 }
 placed[nplaced++]=p;
}
void undoplace(int p){
 nplaced--;
 for(int i=0;i<7;i++){int c=pc[p*7+i];occ[c]=0;cellPiece[c]=-1;
   for(int q=cpstart[c];q<cpstart[c+1];q++){int pp=cplist[q]; if(!feas[pp]){feas[pp]=1; for(int j=0;j<7;j++)cnt[pc[pp*7+j]]++;} }
 }
}
// greedy: fill free cells among 'active' list
int act[NC];
void greedy(int nact){
 // remove occupied/dead from active handled inline
 int live=0;
 for(int i=0;i<nact;i++){ if(!occ[act[i]]) act[live++]=act[i]; }
 while(live>0){
   int bi=-1,bc=1<<30;
   for(int i=0;i<live;i++){
     int c=act[i];
     if(occ[c]){ act[i]=act[--live]; i--; continue; }
     int v=cnt[c];
     if(v<bc){bc=v;bi=i; if(v==0)break;}
   }
   if(bi<0)break;
   if(bc==0){ // dead cell -> hole
     act[bi]=act[--live]; continue;
   }
   int c=act[bi];
   // collect feasible placements covering c
   int idx[600]; int n=0;
   for(int q=cpstart[c];q<cpstart[c+1];q++){int pp=cplist[q]; if(feas[pp]) idx[n++]=pp;}
   int p=idx[rnd(n)];
   doplace(p);
 }
}
void save(const char*fn){
 FILE*f=fopen(fn,"w");
 for(int i=0;i<nplaced;i++){for(int j=0;j<7;j++){int c=pc[placed[i]*7+j];fprintf(f,"%d %d ",c%W,c/W);}fprintf(f,"\n");}
 fclose(f);
}
int main(int argc,char**argv){
 int mode=argc>1?atoi(argv[1]):0; // 0=evenaligned only
 if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
 double timelim=argc>3?atof(argv[3]):60.0;
 int c[7][2];for(int i=0;i<7;i++){c[i][0]=piece[i][0];c[i][1]=piece[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){int t=c[i][0];c[i][0]=c[i][1];c[i][1]=-t;}addshape(c);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}
 pc=malloc(sizeof(int)*7*cap);
 int skipped=0;
 for(int s=0;s<nsh;s++)for(int y=0;y<H;y++)for(int x=0;x<W;x++){
   int ok=1; int tmp[7]; int ev=0;
   for(int i=0;i<7;i++){int nx=x+S[s][i][0],ny=y+S[s][i][1];if(nx>=W||ny>=H){ok=0;break;}tmp[i]=ny*W+nx; if(((nx+ny)&1)==0)ev++;}
   if(!ok)continue;
   if(mode==0 && ev!=4){skipped++;continue;}
   for(int i=0;i<7;i++)pc[np*7+i]=tmp[i];
   np++;
 }
 fprintf(stderr,"placements=%d (filtered %d)\n",np,skipped);
 int *deg=calloc(NC+1,sizeof(int));
 for(int p=0;p<np;p++)for(int i=0;i<7;i++)deg[pc[p*7+i]]++;
 cpstart=malloc(sizeof(int)*(NC+1)); cpstart[0]=0;
 for(int i=0;i<NC;i++)cpstart[i+1]=cpstart[i]+deg[i];
 cplist=malloc(sizeof(int)*cpstart[NC]);
 int *fill=calloc(NC,sizeof(int));
 for(int p=0;p<np;p++)for(int i=0;i<7;i++){int cc=pc[p*7+i];cplist[cpstart[cc]+fill[cc]++]=p;}
 feas=malloc(np); cnt=malloc(sizeof(int)*NC); occ=calloc(NC,1);
 for(int i=0;i<NC;i++)cellPiece[i]=-1;
 clock_t t0=clock();
 int best=0; int bestpieces[400];
 // initial greedy full board
 for(int c2=0;c2<NC;c2++)act[c2]=c2;
 rebuild();
 greedy(NC);
 best=nplaced; memcpy(bestpieces,placed,sizeof(int)*nplaced);
 fprintf(stderr,"init greedy: %d pieces (%.2fs)\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC);
 save("best_ls.txt");
 int winCells[NC];
 long long iters=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC < timelim){
   iters++;
   int r=2+rnd(6); // radius 2..7
   int cx=rnd(W), cy=rnd(H);
   int nwin=0;
   int x0=cx-r, x1=cx+r, y0=cy-r, y1=cy+r;
   if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=W)x1=W-1; if(y1>=H)y1=H-1;
   // collect pieces intersecting window
   int rem[400]; int nrem=0;
   char seen[400]; memset(seen,0,sizeof seen);
   for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){int cc=y*W+x; if(occ[cc]){int pid=cellPiece[cc]; if(!seen[pid]){seen[pid]=1;rem[nrem++]=pid;}}}
   if(nrem==0) continue;
   // remove them (from end)
   int savedPl[400]; int ns=0;
   for(int i=nplaced-1;i>=0;i--){int pid=cellPiece[pc[placed[i]*7]]; if(pid>=0 && seen[pid] && seen[pid]){} }
   // simpler: remove by scanning placed list
   int keep=0; int toremove[400]; int nt=0;
   for(int i=0;i<nplaced;i++){int p=placed[i]; int hit=0; for(int j=0;j<7;j++){int cc=pc[p*7+j]; int yy=cc/W,xx=cc%W; if(xx>=x0&&xx<=x1&&yy>=y0&&yy<=y1){hit=1;break;}} if(hit){toremove[nt++]=p;} else placed[keep++]=p;}
   // rebuild state from scratch given remaining pieces
   nplaced=keep;
   for(int i=0;i<NC;i++){occ[i]=0;cellPiece[i]=-1;}
   for(int i=0;i<nplaced;i++){int p=placed[i];for(int j=0;j<7;j++){int cc=pc[p*7+j];occ[cc]=1;cellPiece[cc]=i;}}
   rebuild();
   int before=nplaced;
   int na=0;
   for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){int cc=y*W+x; if(!occ[cc])act[na++]=cc;}
   greedy(na);
   // also opportunistic fill around window border
   if(nplaced>=before){
     if(nplaced>best){best=nplaced;memcpy(bestpieces,placed,sizeof(int)*nplaced);save("best_ls.txt");}
   } else {
     // revert: undo all pieces added after 'before' then restore toremove
     while(nplaced>before){ undoplace(placed[nplaced-1]); }
     for(int i=0;i<nt;i++){doplace(toremove[i]);}
   }
 }
 printf("best=%d iters=%lld t=%.2f\n",best,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
 return 0;
}
