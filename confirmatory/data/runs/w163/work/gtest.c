#define main packmain
#include "pack.c"
#undef main
int main(int argc,char**argv){
    rs ^= 999;
    genshapes(); genplacements();
    for(int s=0;s<nshapes;s++){ printf("shape %d:",s); for(int i=0;i<PS;i++)printf(" (%d,%d)",shapes[s][i][0],shapes[s][i][1]); printf("\n"); }
    for(int trial=0;trial<5;trial++){
        clearall(); greedyfill(400);
        printf("greedy count=%d\n",ncur);
    }
    // exact min heuristic
    return 0;
}
