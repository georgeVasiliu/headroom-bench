#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 33
#define MAXW 4000
typedef struct { long key; int cost; int perm[N]; } Item;

static Item heap[MAXW+1];
static int hn;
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
    if(hn<MAXW){ hn++; int i=hn; heap[i].key=key; heap[i].cost=cost; memcpy(heap[i].perm,perm,sizeof(int)*N);
        while(i>1 && heap[i/2].key<heap[i].key){ Item t=heap[i]; heap[i]=heap[i/2]; heap[i/2]=t; i/=2; }
    } else if(key<heap[1].key){ heap[1].key=key; heap[1].cost=cost; memcpy(heap[1].perm,perm,sizeof(int)*N);
        int i=1;
        while(1){ int l=2*i,r=l+1,m=i;
            if(l<=hn && heap[l].key>heap[m].key) m=l;
            if(r<=hn && heap[r].key>heap[m].key) m=r;
            if(m==i) break; Item t=heap[i]; heap[i]=heap[m]; heap[m]=t; i=m; }
    }
}

int main(int argc,char**argv){
    unsigned seed=argc>1?(unsigned)atoi(argv[1]):1;
    int W=argc>2?atoi(argv[2]):500;
    srand(seed);
    if(W>MAXW) W=MAXW;
    /* level 1 */
    hn=0;
    int q[N]; q[0]=0;
    hpush((long)gcost(q,1)*1000000+rand()%1000000, gcost(q,1), q);
    for(int n=1;n<N;n++){
        /* expand all items down to n states, keep only W best */
        int cur=hn;
        hn=0;
        Item *curitems=malloc(sizeof(Item)*cur);
        memcpy(curitems,heap+1,sizeof(Item)*cur);
        for(int s=0;s<cur;s++){
            int *pm=curitems[s].perm;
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
        if(hn>W){
            /* truncate heap to W: pop max until size W */
            while(hn>W){
                heap[1]=heap[hn]; hn--;
                int i=1;
                while(1){ int l=2*i,r=l+1,m=i;
                    if(l<=hn && heap[l].key>heap[m].key) m=l;
                    if(r<=hn && heap[r].key>heap[m].key) m=r;
                    if(m==i) break; Item t=heap[i]; heap[i]=heap[m]; heap[m]=t; i=m; }
            }
        }
        int bc=heap[1].cost;
        for(int i=1;i<=hn;i++) if(heap[i].cost<bc) bc=heap[i].cost;
        fprintf(stderr,"level %d beam %d bestcost %d\n",n+1,hn,bc);
        if(bc==0 && n+1==N){
            for(int i=1;i<=hn;i++) if(heap[i].cost==0){
                char path[128]; sprintf(path,"/work/beamsol_%d_%d.txt",seed,i);
                FILE*f=fopen(path,"wb");
                for(int k=0;k<N;k++) fprintf(f,"%d ",heap[i].perm[k]);
                fclose(f);
                printf("FOUND"); for(int k=0;k<N;k++) printf(" %d",heap[i].perm[k]); printf("\n");
                return 0;
            }
        }
    }
    /* dump best few */
    for(int i=1;i<=hn;i++){
        if(heap[i].cost<=4){
            char path[128]; sprintf(path,"/work/beamseed_c%d_s%d_n%d.txt",heap[i].cost,seed,i);
            FILE*f=fopen(path,"wb");
            for(int k=0;k<N;k++) fprintf(f,"%d ",heap[i].perm[k]);
            fclose(f);
        }
    }
    int bc=heap[1].cost; for(int i=1;i<=hn;i++) if(heap[i].cost<bc) bc=heap[i].cost;
    fprintf(stderr,"seed %u final best cost %d\n",seed,bc);
    return 0;
}
