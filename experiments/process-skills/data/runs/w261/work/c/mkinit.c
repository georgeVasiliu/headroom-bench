#include <stdio.h>
#include <stdlib.h>
int main(int argc,char**argv){
  int n=atoi(argv[1]); int mode=atoi(argv[2]); const char*out=argv[3];
  int L[64][64];
  if(mode==0){ /* elementary abelian 2-group: i xor j */
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=i^j;
  } else if(mode==1){ /* dihedral of order n=2m: rotations 0..m-1, reflections m..n-1 */
    int m=n/2;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      int x=i,y=j,r;
      if(x<m&&y<m) r=(x+y)%m;
      else if(x<m&&y>=m) r=m+((x+y-m)%m);
      else if(x>=m&&y<m) r=m+(((x-m-y)%m+m)%m);
      else r=(((x-m)-(y-m))%m+m)%m;
      L[i][j]=r;
    }
  } else { for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(i+j)%n; }
  FILE*f=fopen(out,"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");} fclose(f);
  return 0;
}
