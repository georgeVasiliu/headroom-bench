#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int N; int L[26][26];
int main(int argc,char**argv){
 N=atoi(argv[1]);
 FILE*f=fopen(argv[3],"r");int i,j;for(i=0;i<N;i++)for(j=0;j<N;j++)fscanf(f,"%d",&L[i][j]);fclose(f);
 static int M[26][26]; memcpy(M,L,sizeof M);
 int m=N,p,q; N=2*m;
 for(i=0;i<m;i++)for(p=0;p<2;p++)for(j=0;j<m;j++)for(q=0;q<2;q++)L[i*2+p][j*2+q]=M[i][j]*2+(p^q);
 FILE*g=fopen(argv[4],"w");
 for(i=0;i<N;i++){for(j=0;j<N;j++)fprintf(g,"%d%c",L[i][j],j==N-1?'\n':' ');}
 fclose(g); return 0;}
