#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 33
#define MAXW 200000
typedef struct { long key; int cost; int perm[N]; } Item;

static Item *heap; static int hn, W;
static unsigned char cnt[33*66];

static inline int gcost(int *q,int n){
    memset(cnt,0,33*66);
    int c=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int dx=j-i, dy=q[j]-q[i];
        unsigned char *cp=&cnt[dx*66+dy+33];
        if(*cp) c++;
        (*cp)++;
    }
    return c;
}

static void hpush(long key,int cost,int *perm){
    if(hn<W){ hn++; int i=hn; heap[i].key=key; heap[i].cost=cost; memcpy(heap[i].perm,perm,sizeof(int)*N);
        while(i>1 && heap[i/2].key<heap[i].key){ Item t=heap[i]; heap[i]=heap[i/2]; heap[i/2]=t; i/=2; }
    } else if(key<heap[1].key){ heap[1].key=key; heap[1].cost=cost; memcpy(heap[1].perm,perm,sizeof(int)*N);
        int i=1;
        while(1){ int l=2*i,r=l+1,m=i;
            if(l<=hn && heap[l].key>heap[m].key) m=l;
            if(r<=hn && heap[r].key>heap[m].key) m=r;
            if(m==i) break; Item t=heap[i]; heap[i]=heap[m]; heap[m]=t; i=m; }
    }
}

static void sorter(int *perm,int c,unsigned seed){
    char path[256]; sprintf(path,"/work/seed_c%d_s%u.txt",c,seed);
    FILE*f=fopen(path,"wb"); if(!f)return;
    for(int k=0;k<N;k++) fprintf(f,"%d ",perm[k]);
    fclose(f);
}

int main(int argc,char**argv){
    const char *file=argv[1];
    int n0=atoi(argv[2]);
    W=atoi(argv[3]);
    unsigned seed=argc>4?(unsigned)atoi(argv[4]):1;
    int Wlast=argc>5?atoi(argv[5]):W;
    srand(seed);
    if(W>MAXW) W=MAXW;
    heap=malloc(sizeof(Item)*(MAXW+2));
    hn=0;
    FILE*f=fopen(file,"r");
    if(!f){fprintf(stderr,"no file\n");return 1;}
    char line[4096];
    int q[N];
    while(fgets(line,sizeof line,f)){
        int k=0; char *t=strtok(line," \n");
        while(t && k<N){ q[k++]=atoi(t); t=strtok(NULL," \n"); }
        if(k!=n0) { fprintf(stderr,"bad seed len %d\n",k); return 1; }
        int c=gcost(q,n0);
        if(c==0) hpush(rand()%1000, 0, q);
    }
    fclose(f);
    fprintf(stderr,"initial beam %d\n",hn);
    int n=n0;
    while(n<N){
        int cur=hn;
        Item *curitems=malloc(sizeof(Item)*cur);
        memcpy(curitems,heap+1,sizeof(Item)*cur);
        if(n+1==N) W=Wlast;
        hn=0;
        for(int s=0;s<cur;s++){
            int *pm=curitems[s].perm;
            int basecost=curitems[s].cost;
            for(int pos=0;pos<=n;pos++){
                for(int v=1;v<=n+1;v++){
                    for(int i=0;i<pos;i++) q[i]=(pm[i]<v)?pm[i]:pm[i]+1;
                    q[pos]=v;
                    for(int i=pos;i<n;i++) q[i+1]=(pm[i]<v)?pm[i]:pm[i]+1;
                    int c=gcost(q,n+1);
                    hpush((long)c*1000000+rand()%1000000, c, q);
                }
            }
        }
        free(curitems);
        n++;
        int bc=1<<30;
        for(int i=1;i<=hn;i++) if(heap[i].cost<bc) bc=heap[i].cost;
        fprintf(stderr,"level %d beam %d bestcost %d\n",n,hn,bc);
        if(n==N){
            for(int i=1;i<=hn;i++) if(heap[i].cost<=bc+1) sorter(heap[i].perm,heap[i].cost,seed);
        }
    }
    return 0;
}
