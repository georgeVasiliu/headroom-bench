#include <stdio.h>
int main(){
    /* rows b in Z20: even b -> x+b ; odd b -> b-x  (transversal of D_20 acting on 20 points) */
    FILE*f=fopen("d1200.txt","w");
    for(int b=0;b<20;b++){
        for(int x=0;x<20;x++){
            int v = (b%2==0)? ((x+b)%20) : ((b-x)%20+20)%20;
            fprintf(f,"%d%c",v,x==19?'\n':' ');
        }
    }
    fclose(f);
    return 0;
}
