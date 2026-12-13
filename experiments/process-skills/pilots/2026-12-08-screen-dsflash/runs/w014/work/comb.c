#include <stdio.h>
// exhaustive check that no 11-subset of 0..22 is free of a+2b=3c (distinct)
int n=23,k=11,c[11],found=0;
int ok(){
 for(int i=0;i<k;i++)for(int j=0;j<k;j++){ if(i==j)continue;
   for(int l=0;l<k;l++){ if(l==i||l==j)continue;
     if(c[i]+2*c[j]==3*c[l]) return 0; } }
 return 1;}
void rec(int start,int depth){
 if(found)return;
 if(depth==k){ if(ok()){found=1;printf("FOUND:");for(int i=0;i<k;i++)printf(" %d",c[i]);printf("\n");} return;}
 for(int x=start;x<=n-(k-depth);x++){ c[depth]=x; rec(x+1,depth+1); if(found)return; }
}
int main(){rec(0,0); if(!found)printf("none of size 11\n"); return 0;}
