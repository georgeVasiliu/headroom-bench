#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXC 1000
#define MAXP 20000
static int W,H,tor;
static unsigned char used[MAXC];
static int pls[MAXP][7]; static int npl=0;
static int bycell[MAXC][300]; static int nb[1000];
static long long nodes=0; static long long nodelimit;
static int found=0;
static int sol[MAXP],nsol=0;
static int pcells[8][7][2]; static int nshapes=0;
void norm(int s[7][2], int out[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
      int tx=out[i][0],ty=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=tx; out[j][1]=ty; }
}
int same(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1; }
static int rec(int rem){
  if(rem==0) return 1;
  if(++nodes>nodelimit) return 0;
  int i=-1;
  for(int j=0;j<W*H;j++) if(!used[j]){i=j;break;}
  if(i<0) return 0;
  for(int k=0;k<nb[i];k++){
    int p=bycell[i][k]; int ok=1;
    for(int a=0;a<7;a++) if(used[pls[p][a]]){ok=0;break;}
    if(!ok) continue;
    for(int a=0;a<7;a++) used[pls[p][a]]=1;
    sol[nsol++]=p;
    if(rec(rem-1)) return 1;
    nsol--;
    for(int a=0;a<7;a++) used[pls[p][a]]=0;
    if(nodes>nodelimit) return 0;
  }
  return 0;
}
int trysize(int w,int h,int t,long long lim){
  W=w;H=h;tor=t;npl=0;nodes=0;nodelimit=lim;nsol=0;
  if(w*h%7) return 0;
  if(w*h>MAXC) return 0;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int c2[7][2],refl[7][2],tmp[7][2];
  for(int i=0;i<7;i++){c2[i][0]=base[i][0];c2[i][1]=base[i][1];}
  nshapes=0;
  for(int rot=0;rot<4;rot++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){ refl[i][0]= m? -c2[i][0] : c2[i][0]; refl[i][1]=c2[i][1]; }
      int nz[7][2]; norm(refl,nz);
      int dup=0; for(int k=0;k<nshapes;k++) if(same(pcells[k],nz)){dup=1;break;}
      if(!dup){ for(int i=0;i<7;i++){pcells[nshapes][i][0]=nz[i][0];pcells[nshapes][i][1]=nz[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=c2[i][1]; tmp[i][1]=-c2[i][0]; }
    for(int i=0;i<7;i++){ c2[i][0]=tmp[i][0]; c2[i][1]=tmp[i][1]; }
  }
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){ if(pcells[s][i][0]>mw)mw=pcells[s][i][0]; if(pcells[s][i][1]>mh)mh=pcells[s][i][1]; }
    if(mw+1>w||mh+1>h) continue;
    for(int dx=0;dx<w;dx++) for(int dy=0;dy<h;dy++){
      int cells[7]; int dup=0;
      for(int i=0;i<7;i++){
        int x,y;
        if(tor){ x=(pcells[s][i][0]+dx)%w; y=(pcells[s][i][1]+dy)%h; }
        else { x=pcells[s][i][0]+dx; y=pcells[s][i][1]+dy; if(x>=w||y>=h){dup=1;break;} }
        cells[i]=y*w+x;
      }
      if(dup) continue;
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(cells[b]<cells[a]){int t2=cells[a];cells[a]=cells[b];cells[b]=t2;}
      int d2=0; for(int q=0;q<npl;q++){int e=1;for(int a=0;a<7;a++) if(pls[q][a]!=cells[a]){e=0;break;} if(e){d2=1;break;}}
      if(d2) continue;
      if(npl>=MAXP) return 0;
      for(int a=0;a<7;a++) pls[npl][a]=cells[a];
      npl++;
    }
  }
  for(int i=0;i<w*h;i++){ nb[i]=0; used[i]=0; }
  for(int p=0;p<npl;p++) for(int a=0;a<7;a++){ int c=pls[p][a]; if(nb[c]<300) bycell[c][nb[c]++]=p; }
  int r=rec(w*h/7);
  if(r){
    printf("TILE %dx%d%s pieces=%d nodes=%lld\n",w,h,tor?"T":"",nsol,nodes);
    fflush(stdout);
    FILE*f=fopen(tor?"torus_sol.txt":"rect_sol.txt","w");
    for(int i=0;i<nsol;i++){ for(int a=0;a<7;a++) fprintf(f,"%s%d %d",a?" ":"",pls[sol[i]][a]%w,pls[sol[i]][a]/w); fprintf(f,"\n"); }
    fclose(f);
  } else printf("no %dx%d%s nodes=%lld\n",w,h,tor?"T":"",nodes);
  fflush(stdout);
  return r;
}
int main(int argc,char**argv){
  long long lim=atoll(argv[1]);
  int sizes[][2]={{7,4},{4,7},{7,7},{7,8},{7,9},{7,11},{7,14},{8,7},{14,14},{21,14},{21,21},{14,21},{28,28},{21,7},{28,7},{35,7}};
  for(int i=0;i<16;i++) trysize(sizes[i][0],sizes[i][1],1,lim);
  return 0;
}
