#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct{int x,y;}Pt;
static int W=47,H=47;
static const int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
Pt shapes[8][7]; int nsh=0;
static int normadd(Pt*c,Pt*out){int mx=1000,my=1000;for(int i=0;i<7;i++){if(c[i].x<mx)mx=c[i].x;if(c[i].y<my)my=c[i].y;}for(int i=0;i<7;i++){out[i].x=c[i].x-mx;out[i].y=c[i].y-my;}return 0;}
static int cmppt(const void*a,const void*b){const Pt*p=a,*q=b;if(p->x!=q->x)return p->x-q->x;return p->y-q->y;}
static int eqs(Pt*a,Pt*b){for(int i=0;i<7;i++)if(a[i].x!=b[i].x||a[i].y!=b[i].y)return 0;return 1;}
static void addshape(Pt*c){Pt t[7],o[7];memcpy(t,c,sizeof t);qsort(t,7,sizeof(Pt),cmppt);normadd(t,o);for(int i=0;i<nsh;i++)if(eqs(shapes[i],o))return;memcpy(shapes[nsh],o,sizeof o);nsh++;}
int cov[47*47]; int pl[40000][7]; int np=0; FILE*out;
int main(){
 Pt cur[7],tmp[7]; for(int i=0;i<7;i++){cur[i].x=P[i][0];cur[i].y=P[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){tmp[i].x=cur[i].y;tmp[i].y=-cur[i].x;}memcpy(cur,tmp,sizeof tmp);addshape(cur);for(int i=0;i<7;i++){tmp[i].x=-cur[i].x;tmp[i].y=cur[i].y;}addshape(tmp);}
 for(int s=0;s<nsh;s++){int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i].x+1>w)w=shapes[s][i].x+1;if(shapes[s][i].y+1>h)h=shapes[s][i].y+1;}
  for(int dx=0;dx+w<=W;dx++)for(int dy=0;dy+h<=H;dy++){for(int i=0;i<7;i++)pl[np][i]=(shapes[s][i].y+dy)*W+shapes[s][i].x+dx;np++;}}
 fprintf(stderr,"nsh %d np %d\n",nsh,np);
 memset(cov,0,sizeof cov);
 int placed=0; int total=0; out=fopen("gout.txt","w");
 for(;;){
   /* find uncovered cell with fewest free placements */
   int bc=-1,bv=1<<30,bi=-1;
   for(int c=0;c<W*H;c++) if(!cov[c]){
     int cnt=0,last=-1;
     for(int p=0;p<np;p++){int ok=1;for(int i=0;i<7;i++)if(cov[pl[p][i]]){ok=0;break;} if(ok){cnt++;last=p;if(cnt>bv)break;}}
     if(cnt<bv){bv=cnt;bc=c;bi=last;if(cnt==0)break;}
   }
   if(bv==0||bc<0)break;
   for(int i=0;i<7;i++)cov[pl[bi][i]]=1; for(int i=0;i<7;i++)fprintf(out,"%d %d ",pl[bi][i]%W,pl[bi][i]/W); fprintf(out,"\n"); placed++; total+=7;
   if(placed%50==0)fprintf(stderr,"placed %d\n",placed);
 }
 fclose(out); printf("greedy placed %d\n",placed);
 return 0;
}
