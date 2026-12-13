#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H;
#define MAXCELL 4096
#define MAXPL 40000
int ncells;
typedef struct { int c[7]; } Pl;
Pl pl[MAXPL]; int npl=0;
int *cellstart; int *cellpl; // CSR: placements covering cell i
int cov[MAXCELL];
int shape[8][7][2]={{0}};
int nsh;
void norm(int s[7][2], int out[7][2]){
  int mx=1<<30,my=1<<30,i;
  for(i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  for(i=0;i<7;i++){out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my;}
}
void gen(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],t[7][2],i,j;
  for(i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  nsh=0;
  for(int r=0;r<4;r++){
    // rotate
    for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}
    for(i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
    for(int m=0;m<2;m++){
      int s2[7][2];
      for(i=0;i<7;i++){ s2[i][0]= m? -cur[i][0]:cur[i][0]; s2[i][1]=cur[i][1]; }
      int o[7][2]; norm(s2,o);
      // dedupe
      int dup=0;
      for(int k=0;k<nsh;k++){
        // compare as sets
        int cnt=0;
        for(i=0;i<7;i++) for(j=0;j<7;j++) if(o[i][0]==shape[k][j][0]&&o[i][1]==shape[k][j][1]) {cnt++;break;}
        if(cnt==7) dup=1;
      }
      if(!dup){ for(i=0;i<7;i++){shape[nsh][i][0]=o[i][0];shape[nsh][i][1]=o[i][1];} nsh++; }
    }
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  gen();
  printf("nsh=%d\n",nsh);
  ncells=W*H;
  // enumerate placements
  for(int s=0;s<nsh;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){ if(shape[s][i][0]>mw)mw=shape[s][i][0]; if(shape[s][i][1]>mh)mh=shape[s][i][1];}
    for(int ox=0;ox+ (mw+1) <= W; ox++) for(int oy=0;oy+(mh+1)<=H;oy++){
      Pl p; for(int i=0;i<7;i++){ p.c[i]=(oy+shape[s][i][1])*W+(ox+shape[s][i][0]); }
      pl[npl++]=p;
    }
  }
  printf("npl=%d\n",npl);
  return 0;
}
