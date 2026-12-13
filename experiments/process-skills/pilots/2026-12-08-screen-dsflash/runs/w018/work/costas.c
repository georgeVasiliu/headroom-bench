#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 40
static int p[MAXN];
static unsigned char used[MAXN][2*MAXN+1];
static long countAt[MAXN+1];
static int found=0;
static int foundP[MAXN];
static int target=33;

static int is_costas(int n){
    memset(used,0,sizeof used);
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int dx=j-i, dy=p[j]-p[i]+MAXN;
        if(dy<0||dy>2*MAXN) return 0;
        if(used[dx][dy]) return 0;
        used[dx][dy]=1;
    }
    return 1;
}

static void rec(int n){
    countAt[n]++;
    if(n==target){
        if(!found){ memcpy(foundP,p,sizeof(int)*n); found=1; }
        return;
    }
    int base[MAXN];
    memcpy(base,p,sizeof(int)*n);
    for(int c=0;c<4;c++){
        if(c==0){ p[0]=n+1; for(int i=0;i<n;i++) p[i+1]=base[i]; }
        else if(c==1){ p[0]=1; for(int i=0;i<n;i++) p[i+1]=base[i]+1; }
        else if(c==2){ for(int i=0;i<n;i++) p[i]=base[i]; p[n]=n+1; }
        else { for(int i=0;i<n;i++) p[i]=base[i]+1; p[n]=1; }
        if(is_costas(n+1)) rec(n+1);
    }
    memcpy(p,base,sizeof(int)*n);
}

int main(int argc,char**argv){
    if(argc>1) target=atoi(argv[1]);
    p[0]=1;
    rec(1);
    for(int n=1;n<=target;n++) printf("order %d: %ld arrays\n",n,countAt[n]);
    if(found){
        printf("FOUND:");
        for(int i=0;i<target;i++) printf(" %d",foundP[i]);
        printf("\n");
        FILE*f=fopen("/work/costas_sol.txt","wb");
        for(int i=0;i<target;i++) fprintf(f,"%d ",foundP[i]);
        fclose(f);
    } else printf("NONE\n");
    return 0;
}
