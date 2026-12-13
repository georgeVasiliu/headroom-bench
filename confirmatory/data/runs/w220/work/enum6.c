#include <stdio.h>
#include <string.h>
int n=6;
int L[6][6];
int colused[6]; /* bitmask per column */
int bestcnt=0; long long cnt=0; int bestL[6][6];
int tcount(void){
  int tot=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int posj[6]; for(int c=0;c<n;c++) posj[L[j][c]]=c;
    int t=0;
    for(int c=0;c<n;c++){int x=posj[L[i][c]]; if(x!=c&&posj[L[i][x]]==c)t++;}
    tot+=t/2;
  }
  return tot;
}
void rec(int r,int c,int rowmask){
  if(r==n){ cnt++; int t=tcount(); if(t>bestcnt){bestcnt=t; memcpy(bestL,L,sizeof(L));} return; }
  if(c==n){ rec(r+1,1,0); return; }
  for(int s=0;s<n;s++){
    if(rowmask>>s&1) continue;
    if(colused[c]>>s&1) continue;
    /* reduced: first row 0,1,..; first col 0..; here fix row0 identity and col0 = r */
    if(r==0 && s!=c) continue;
    if(c==0 && s!=r) continue;
    L[r][c]=s; colused[c]|=1<<s;
    rec(r,c+1,rowmask|1<<s);
    colused[c]&=~(1<<s);
  }
}
int main(){ memset(colused,0,sizeof(colused)); rec(0,0,0);
  printf("reduced count %lld best %d\n",cnt,bestcnt);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
  return 0;}
