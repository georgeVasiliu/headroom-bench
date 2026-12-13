#include <stdio.h>
int main(){int n=20;int L[20][20];
 /* D_20: elements (i,e) i in Z10, e in Z2 ; (i,e)(j,f)=(i+(-1)^e j, e+f) */
 for(int r=0;r<n;r++){int i=r%10,e=r/10;for(int c=0;c<n;c++){int j=c%10,f=c/10;int jj=(e? (10-j)%10 : j);int ee=e^f;L[r][c]=(i+jj)%10 + 10*ee;}}
 for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf(c?" %d":"%d",L[r][c]);printf("\n");}
 int cnt=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){int s[20];for(int c=0;c<n;c++)s[L[a][c]]=L[b][c];for(int x=0;x<n;x++)if(s[x]!=x&&s[s[x]]==x)cnt++;}
 fprintf(stderr,"intercalates=%d\n",cnt/2);return 0;}
