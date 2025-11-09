#include "Graph.h"
int main(int argc, char *argv[]) {
    if(argc < 4){
        printf("Usage: %s <graph_bin> <K> <Q>\n", argc>0?argv[0]:"program");
        return 1;
    }
    puts("\n-----------------------------------------------------------------------------------------");
    Graph *graph = new Graph(argv[1], atoi(argv[2]), atoi(argv[3]));
    printf("#Filename=%s\n#K=%d\n#Q=%d\n", argv[1], atoi(argv[2]), atoi(argv[3]));
    graph->read(); 
    graph->search(); 
    graph->write(); // delete graph;
    puts("-----------------------------------------------------------------------------------------\n");
}
