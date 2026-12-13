#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int n, best=0, bestL[8][8];
int L[8][8]; // rows are permutations
int colcnt[8][8]; // colcnt[c][s]
int perms[5040][8], nperms;
int curI=0;
void countI(){
  int tot=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int c=0;
    for(int c1=0;c1<n;c1++){int x=L[i][c1],y=L[j][c1];
      // find c2 with L[j][c2]==x and check L[i][c2]==y
      for(int c2=0;c2<n;c2++) if(L[j][c2]==x){ if(L[i][c2]==y) c++; break;}
    }
    tot+=c;
  }
  if(tot>best){best=tot;memcpy(bestL,L,sizeof(int)*n*n);}
}
int rowused[8]; // which perms used
void rec(int r,int start){
  if(r==n){countI();return;}
  for(int p=start;p<nperms;p++){
    int *pm=perms[p]; int ok=1;
    for(int c=0;c<n;c++) if(colcnt[c][pm[c]]){ok=0;break;}
    if(!ok)continue;
    memcpy(L[r],pm,sizeof(int)*n);
    for(int c=0;c<n;c++)colcnt[c][pm[c]]++;
    rec(r+1,p+1);
    for(int c=0;c<n;c++)colcnt[c][pm[c]]--;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  // generate perms in lex order
  int a[8]; for(int i=0;i<n;i++)a[i]=i;
  nperms=0;
  while(1){ memcpy(perms[nperms],a,sizeof(int)*n); nperms++; 
    int i=n-2; while(i>=0&&a[i]>a[i+1])i--; if(i<0)break; int j=n-1; while(a[j]<a[i])j--; int t=a[i];a[i]=a[j];a[j]=t;
    for(int x=i+1,y=n-1;x<y;x++,y--){t=a[x];a[x]=a[y];a[y]=t;}
  }
  memset(colcnt,0,sizeof colcnt);
  memcpy(L[0],perms[0],sizeof(int)*n);
  for(int c=0;c<n;c++)colcnt[c][perms[0][c]]++;
  rec(1,1);
  printf("n=%d exactmax=%d\n",n,best);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
  return 0;
}
