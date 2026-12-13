#include <stdio.h>
#include <string.h>
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int S[8][7][2]; int nsh=0;
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
void addshape(int c[7][2]){int o[7][2];norm(c,o);int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=S[i][j][0]*100+S[i][j][1];int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0;if(eq)return;}
 for(i=0;i<7;i++){S[nsh][i][0]=a[i]/100;S[nsh][i][1]=a[i]%100;}nsh++;}
int main(){
 int c[7][2];for(int i=0;i<7;i++){c[i][0]=piece[i][0];c[i][1]=piece[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){int t=c[i][0];c[i][0]=c[i][1];c[i][1]=-t;}addshape(c);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}
 for(int s=0;s<nsh;s++){
  printf("orient %d:",s);
  for(int i=0;i<7;i++)printf(" (%d,%d)",S[s][i][0],S[s][i][1]);
  // even cells (x+y even), find center=cell whose diag neighbors are the others
  printf("  even:");
  int ev[4][2],ne=0;
  for(int i=0;i<7;i++)if(((S[s][i][0]+S[s][i][1])&1)==0){ev[ne][0]=S[s][i][0];ev[ne][1]=S[s][i][1];ne++;}
  for(int i=0;i<ne;i++)printf(" (%d,%d)[%s]",ev[i][0],ev[i][1],((ev[i][0]&1)==0)?"EE":"OO");
  printf("  odd:");
  for(int i=0;i<7;i++)if(((S[s][i][0]+S[s][i][1])&1))printf(" (%d,%d)",S[s][i][0],S[s][i][1]);
  printf("\n");
 }
 return 0;
}
