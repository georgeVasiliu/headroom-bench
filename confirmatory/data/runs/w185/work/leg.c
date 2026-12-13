#include <stdio.h>
#include <stdlib.h>
#define N 178
static int pw(int a,int e,int p){long long r=1,b=a;while(e){if(e&1)r=r*b%p;b=b*b%p;e>>=1;}return (int)r;}
int main(){
 long long best=2537;int bp=0,br=0,bs=0;int bb[N];
 static int a[600],b[600];
 for(int p=179;p<=211;p++){
  int pr=1;for(int d=2;d*d<=p;d++)if(p%d==0){pr=0;break;}if(!pr)continue;
  a[0]=1;for(int i=1;i<p;i++)a[i]=(pw(i,(p-1)/2,p)==1)?1:-1;
  for(int r=0;r<p;r++){
   for(int i=0;i<p;i++)b[i]=a[(r+i)%p];
   for(int s=0;s<=p-N;s++){
    long long E=0;
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=b[s+i]*b[s+i+k];E+=(long long)c*c;if(E>=best)break;}
    if(E<best){best=E;bp=p;br=r;bs=s;for(int i=0;i<N;i++)bb[i]=b[s+i];fprintf(stderr,"new E=%lld p=%d r=%d s=%d\n",best,p,r,s);}
   }
  }
 }
 FILE*f=fopen("/work/legbest.txt","w");if(bp){for(int i=0;i<N;i++)fputc(bb[i]>0?'+':'-',f);fputc('\n',f);}fclose(f);
 fprintf(stderr,"DONE best=%lld p=%d r=%d s=%d\n",best,bp,br,bs);
 return 0;
}
