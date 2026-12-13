#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* generic d-dimensional torus grid (d=2 or 3), SA with backbite moves */
static int D;
static int dim[3];
static int NV;
static int (*nb)[6];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline unsigned rndn(unsigned n){ return (unsigned)(rnd()%(unsigned long long)n); }

static int *buf; static int head,tail;
static unsigned char *vis;
static int *pos;
static int *bestPath; static int bestLen=0;
static const char *outfile;

static void saveBest(void){
    int len=tail-head+1;
    for(int i=0;i<len;i++) bestPath[i]=buf[head+i];
    bestLen=len;
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<len;i++){
        int v=bestPath[i];
        for(int k=0;k<D;k++){ int c=v%dim[k]; v/=dim[k]; fprintf(f,"%d%c",c,k==D-1?'\n':' '); }
    }
    fclose(f);
}

int main(int argc,char**argv){
    /* args: d dims... seed iters ptrim [startfile] */
    D=atoi(argv[1]);
    NV=1; for(int k=0;k<D;k++){ dim[k]=atoi(argv[2+k]); NV*=dim[k]; }
    int ai=2+D;
    rs = strtoull(argv[ai],0,10)*2654435761ULL+12345; ai++;
    long long iters = atoll(argv[ai]); ai++;
    double ptrim = atof(argv[ai]); ai++;
    outfile = (argc>ai)? argv[ai] : "best_tmp.txt";

    nb = malloc(sizeof(int)*6*NV);
    vis = calloc(NV,1); pos = malloc(sizeof(int)*NV);
    buf = malloc(sizeof(int)*2*NV); bestPath = malloc(sizeof(int)*NV);
    int stride[3]; stride[D-1]=1; for(int k=D-2;k>=0;k--) stride[k]=stride[k+1]*dim[k+1];
    for(int v=0; v<NV; v++){
        int c[3]; int t=v; for(int k=D-1;k>=0;k--){ c[k]=t%dim[k]; t/=dim[k]; }
        int m=0;
        for(int k=0;k<D;k++){
            int c2[3]; memcpy(c2,c,sizeof(c));
            c2[k]=(c[k]+1)%dim[k]; nb[v][m++]=c2[0]*stride[0]+(D>1?c2[1]*stride[1]:0)+(D>2?c2[2]:0);
            c2[k]=(c[k]+dim[k]-1)%dim[k]; nb[v][m++]=c2[0]*stride[0]+(D>1?c2[1]*stride[1]:0)+(D>2?c2[2]:0);
        }
    }
    memset(pos,-1,sizeof(int)*NV);
    head=NV; tail=NV;
    int s=rndn(NV); buf[head]=s; vis[s]=1; pos[s]=0;
    int deg=2*D;
    for(long long it=0; it<iters; it++){
        int len=tail-head+1;
        if(len>bestLen) saveBest();
        int side = rndn(2);
        int endv = side? buf[tail] : buf[head];
        if(ptrim>0 && (rnd()&0xFFFF) < (unsigned long long)(ptrim*65536)){
            if(len>1){
                if(side){ pos[buf[tail]]=-1; vis[buf[tail]]=0; tail--; }
                else { pos[buf[head]]=-1; vis[buf[head]]=0; head++; }
            }
            continue;
        }
        int u = nb[endv][rndn(deg)];
        if(!vis[u]){
            int ok=1;
            for(int j=0;j<deg;j++){ int w=nb[u][j]; if(w!=endv && vis[w]){ok=0;break;} }
            if(ok){
                if(side){ buf[++tail]=u; } else { buf[--head]=u; }
                vis[u]=1;
                for(int i=head;i<=tail;i++) pos[buf[i]]=i-head;
            }
            continue;
        }
        int j=pos[u];
        if(side){
            if(j>=len-2) continue;
            int a=head+j+1,b=tail;
            while(a<b){ int t=buf[a];buf[a]=buf[b];buf[b]=t; a++;b--; }
            for(int i=head+j+1;i<=tail;i++) pos[buf[i]]=i-head;
        } else {
            if(j<=1) continue;
            int a=head,b=head+j;
            while(a<b){ int t=buf[a];buf[a]=buf[b];buf[b]=t; a++;b--; }
            for(int i=head;i<=head+j;i++) pos[buf[i]]=i-head;
        }
    }
    int len=tail-head+1;
    if(len>bestLen) saveBest();
    printf("best=%d\n",bestLen);
    return 0;
}
