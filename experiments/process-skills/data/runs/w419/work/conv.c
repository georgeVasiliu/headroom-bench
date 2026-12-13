#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
static int E178(int*a,int n){int e=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=c*c;}return e;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); static char buf[1000]; fscanf(f,"%s",buf); fclose(f);
  int n=strlen(buf); int s[300]; for(int i=0;i<n;i++) s[i]=buf[i]=='+'?1:-1;
  int best=INT_MAX; int bestseq[300]; int bp,bs;
  for(int p=0;p<=n;p++) for(int sg=0;sg<2;sg++){
    int b[300]; for(int i=0;i<p;i++)b[i]=s[i]; b[p]=sg?1:-1; for(int i=p;i<n;i++)b[i+1]=s[i];
    int e=E178(b,n+1); if(e<best){best=e;bp=p;bs=sg;}
  }
  printf("n=%d E_parent=%d  best inserted E=%d at p=%d sign=%d\n",n,E178(s,n),best,bp,bs);
  {int b[300]; for(int i=0;i<bp;i++)b[i]=s[i]; b[bp]=bs?1:-1; for(int i=bp;i<n;i++)b[i+1]=s[i];
   FILE*g=fopen("/work/conv.txt","w"); for(int i=0;i<n+1;i++) fputc(b[i]>0?'+':'-',g); fputc('\n',g); fclose(g);}
  /* also delete-one from a 179-length input if given */
  return 0;
}
