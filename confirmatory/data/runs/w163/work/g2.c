#define main packmain
#include "pack.c"
#undef main
static void viz(void){
    char g[N][N+1]; memset(g,'.',sizeof(g));
    for(int i=0;i<N;i++) g[i][N]=0;
    for(int i=0;i<ncur;i++){ int p=curlist[i]; for(int j=0;j<PS;j++) g[pl[p][j]/N][pl[p][j]%N]='#'; }
    for(int y=0;y<N;y++) printf("%s\n",g[y]);
}
/* leftmost-topmost uncovered cell strategy */
static void greedy2(void){
    for(int iter=0;iter<3000;iter++){
        int c=-1;
        for(int i=0;i<NC;i++) if(!cover[i]){c=i;break;}
        if(c<0) break;
        int cand[80],nc=0;
        for(int k=0;k<cln[c];k++) if(blocked[cl[c][k]]==0) cand[nc++]=cl[c][k];
        if(nc==0) break;
        addp(cand[rnd()%nc]);
    }
}
int main(){
    rs^=7;
    genshapes(); genplacements();
    clearall(); greedy2();
    printf("greedy2 count=%d\n",ncur);
    viz();
    return 0;
}
