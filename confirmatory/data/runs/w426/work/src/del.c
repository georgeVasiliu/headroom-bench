#include <stdio.h>
#include <string.h>
#include <limits.h>
static int rd(const char*fn,int*out){FILE*f=fopen(fn,"r");int c,n=0;while((c=fgetc(f))!=EOF){if(c=='+')out[n++]=1;else if(c=='-')out[n++]=-1;}fclose(f);return n;}
static int energy(int*a,int n){int E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];E+=c*c;}return E;}
int main(int argc,char**argv){
    int bestE=INT_MAX,bestFile=-1,bestP=-1,bestSeq[300];
    for(int fi=1;fi<argc;fi++){
        int a[300],b[300]; int L=rd(argv[fi],a); if(L<2)continue;
        int Efull=energy(a,L);
        for(int p=0;p<L;p++){
            int q=0; for(int i=0;i<L;i++) if(i!=p) b[q++]=a[i];
            int E=energy(b,q);
            if(E<bestE){bestE=E;bestFile=fi;bestP=p;memcpy(bestSeq,b,sizeof(int)*q);}
        }
        printf("%s L=%d E=%d\n",argv[fi],L,Efull);
    }
    printf("BEST E=%d from %s del=%d\n",bestE,argv[bestFile],bestP);
    FILE*f=fopen("/work/best178.txt","w");
    for(int i=0;i<178;i++)fputc(bestSeq[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
    return 0;
}
