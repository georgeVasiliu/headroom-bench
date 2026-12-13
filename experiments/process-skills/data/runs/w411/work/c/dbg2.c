#include <stdio.h>
#include <stdint.h>
#include <string.h>
static int W=47,H=47;
static uint64_t av[64];
static int regions_ok(int holesLeft){
    uint64_t rem[64]; memcpy(rem,av,sizeof(uint64_t)*H);
    int need=0;
    for(int r=0;r<H;r++){
        while(rem[r]){
            int b=__builtin_ctzll(rem[r]);
            uint64_t cur[64]; memset(cur,0,sizeof(uint64_t)*H);
            cur[r]=1ULL<<b; rem[r]&=~(1ULL<<b);
            int size=1; int active=1;
            while(active){
                active=0;
                for(int y=0;y<H;y++){
                    if(!cur[y]) continue;
                    uint64_t n=cur[y];
                    if(y>0)n|=cur[y-1];
                    if(y<H-1)n|=cur[y+1];
                    n|=(cur[y]<<1)|(cur[y]>>1);
                    n&=rem[y];
                    if(n){ size+=__builtin_popcountll(n); rem[y]&=~n; cur[y]|=n; active=1; }
                }
            }
            printf("comp at row %d size %d\n",r,size);
            need += size%7;
            if(need>holesLeft) return 0;
        }
    }
    return 1;
}
int main(){for(int y=0;y<H;y++)av[y]=(1ULL<<W)-1; printf("ok=%d\n",regions_ok(4));}
