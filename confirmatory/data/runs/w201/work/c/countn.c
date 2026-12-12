#include <stdio.h>
#include <stdlib.h>
int main(int argc,char**argv){int n=atoi(argv[2]);int L[20][20];FILE*f=fopen(argv[1],"r");
for(int i=0;i<n;i++)for(int j=0;j<n;j++)fscanf(f,"%d",&L[i][j]);fclose(f);
int tot=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){int sig[20];for(int c=0;c<n;c++)sig[L[a][c]]=L[b][c];int cnt=0;for(int s=0;s<n;s++)if(sig[sig[s]]==s&&sig[s]>s)cnt++;tot+=cnt;}
printf("T=%d\n",tot);return 0;}
