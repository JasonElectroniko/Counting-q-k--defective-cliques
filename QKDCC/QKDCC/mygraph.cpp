#include "Graph.h"
#include "Exactcount.h"

using namespace std;
Graph::Graph(const char *_dir, const int _K, const int _Q) {
	dir = string(_dir);
	K = _K;
    Q = _Q;
	n = m = 0;
    count_Q = 0;
	pstart = nullptr;
	pend = pend_buf = nullptr;
	edges = nullptr;
	maxDeg=0;

	s_degree = s_edges = NULL;
	s_pstart = s_pend = NULL;
	s_peel_sequence = s_core = NULL;
	s_vis = NULL;
	s_heap = NULL;

	s_edgelist_pointer = NULL;
	s_tri_cnt = s_edge_list = NULL;
	s_active_edgelist = NULL;
	s_deleted = NULL;
	
}

Graph::~Graph() {
	if(pstart != nullptr) {
		delete[] pstart;
		pstart = nullptr;
	}
	if(pend != nullptr) {
		delete[] pend;
		pend = nullptr;
	}
	if(pend_buf != NULL) {
		delete[] pend_buf;
		pend_buf = NULL;
	}
	if(edges != nullptr) {
		delete[] edges;
		edges = nullptr;
	}
	if(s_degree != NULL) {
		delete[] s_degree;
		s_degree = NULL;
	}
	if(s_pstart != NULL) {
		delete[] s_pstart;
		s_pstart = NULL;
	}
	if(s_pend != NULL) {
		delete[] s_pend;
		s_pend = NULL;
	}
	if(s_edges != NULL) {
		delete[] s_edges;
		s_edges = NULL;
	}
	if(s_peel_sequence != NULL) {
		delete[] s_peel_sequence;
		s_peel_sequence = NULL;
	}
	if(s_core != NULL) {
		delete[] s_core;
		s_core = NULL;
	}
	if(s_vis != NULL) {
		delete[] s_vis;
		s_vis = NULL;
	}
	if(s_heap != NULL) {
		delete s_heap;
		s_heap = NULL;
	}
	if(s_edgelist_pointer != NULL) {
		delete[] s_edgelist_pointer;
		s_edgelist_pointer = NULL;
	}
	if(s_active_edgelist != NULL) {
		delete[] s_active_edgelist;
		s_active_edgelist = NULL;
	}
	if(s_deleted != NULL) {
		delete[] s_deleted;
		s_deleted = NULL;
	}
}

void Graph::read() {
	FILE *f = fopen(dir.c_str(), "rb");
	fread(&n, sizeof(int), 1, f); fread(&n, sizeof(int), 1, f); fread(&m, sizeof(int), 1, f);
#ifdef _TEST_
	printf("#n=%d\n#m=%d\n", n, m/2);
#else 
	printf("\tn = %d; m = %d (undirected)\n", n, m/2);
#endif
	

	int *degree = new int[n];
	fread(degree, sizeof(int), n, f);
	if(pstart == nullptr) pstart = new int[n+1];
	if(edges == nullptr) edges = new int[m];

	pstart[0] = 0;
	for(int i = 0;i < n;i ++) {
		if(degree[i] > 0) {
			
			fread(edges+pstart[i], sizeof(int), degree[i], f);

			// remove self loops and parallel edges
			int *buff = edges+pstart[i];
			sort(buff, buff+degree[i]);
			int idx = 0;
			for(int j = 0;j < degree[i];j ++) {
				if(buff[j] >= n) printf("vertex id %u wrong\n", buff[j]);
				if(buff[j] == i||(j > 0&&buff[j] == buff[j-1])) continue;//buff[j]==i-->exist selfloop, buff[j]==buff[j-1]-->exist parallel edges
				buff[idx ++] = buff[j];
			}
			degree[i] = idx;
			maxDeg=max(maxDeg, degree[i]);
		}

		pstart[i+1] = pstart[i] + degree[i];
	}
	printf("max degree: %d\n", maxDeg);
	fclose(f);
	delete[] degree;
}

void Graph::write() {
    printf("*** (TEST...)Total count is %lld\n", (long long)count_Q);
}

void Graph::search() {
	Timer t;

	int *seq = new int[n];
	int *core = new int[n];
	int *deg = new int[n];
	char *vis = new char[n];

    ListLinearHeap *heap = new ListLinearHeap(n, n-1);
    degen(n, seq, core, pstart, edges, deg, vis, heap, false);
    delete heap;
    delete[] vis;

    // Q-driven core shrink: keep vertices with core >= max(0, Q-1-K)
    {
        int *out_mapping0 = new int[n];
        int *rid0 = new int[n];
        shrink_graph(n, m, seq, core, out_mapping0, NULL, rid0, pstart, edges);
        delete[] out_mapping0;
        delete[] rid0;
    }

    for(int i = 0;i < n;i ++) deg[i] = pstart[i+1] - pstart[i];
	ListLinearHeap *linear_heap = new ListLinearHeap(n, n-1);
	linear_heap->init(n, n-1, seq, deg);

	pend = new int[n];
	pend_buf = new int[n];
	int *edge_list = new int[m];
	int *edgelist_pointer = new int[m];
	int *tri_cnt = new int[m/2];
    int *rid = new int[n];
	oriented_triangle_counting(n, m, seq, pstart, pend, edges, edgelist_pointer, rid);
	reorganize_oriented_graph(n, tri_cnt, edge_list, pstart, pend, pend_buf, edges, edgelist_pointer, rid);
	int *active_edgelist = new int[m>>1]; int active_edgelist_n = m>>1;
	for(int i = 0;i < (m>>1);i ++) active_edgelist[i] = i;
	for(int i = 0;i < n;i ++) pend[i] = pstart[i+1];
	int *Qe = new int[m>>1];
	char *deleted = new char[m>>1]; memset(deleted, 0, sizeof(char)*(m>>1));
	char *exists = new char[n]; memset(exists, 0, sizeof(char)*n);
	int *Qv = new int[n]; int Qv_n = 0;

    m -= 2*peeling(n, linear_heap, Qv, Qv_n, Q-1-K, Qe, Q-K-2, tri_cnt, active_edgelist, active_edgelist_n, edge_list, edgelist_pointer, deleted, deg, pstart, pend, edges, exists);
    printf("*** Core-Truss Shrink: n = %d, m = %d, Density = %.2f%%\n", n-Qv_n, m/2, double(m)/(n-Qv_n)/(n-Qv_n-1)*100);

	Timer tt;
    // Prepare subgraph buffers for downstream subgraph processing (MSearcher)
    int max_n = n - Qv_n;
    s_degree = new int[max_n];
    s_pstart = new int[max_n+1];
    s_pend = new int[max_n];
    s_edges = new int[m];
    s_peel_sequence = new int[max_n];
    s_core = new int[max_n];
    s_vis = new char[max_n];
    s_heap = new ListLinearHeap(max_n, max_n-1);
    s_edgelist_pointer = new int[m];
    s_tri_cnt = new int[m/2];
    s_edge_list = new int[m];
    s_active_edgelist = new int[m/2];
    s_deleted = new char[m/2];

    vector<pair<int,int> > vp; vp.reserve(m/2);
	int *t_degree = new int[n];
	for(int i = 0;i < n && m;i ++) {
		int u, key; linear_heap->pop_min(u, key);
        if(key < Q-1-K) {
			if(deg[u] != 0) {
				Qv[0] = u; Qv_n = 1;
                m -= 2*peeling(n, linear_heap, Qv, Qv_n, Q-1-K, Qe, Q-K-2, tri_cnt, active_edgelist, active_edgelist_n, edge_list, edgelist_pointer, deleted, deg, pstart, pend, edges, exists);
			}
			continue;
		}
		if(!m) break;

		int *ids = Qv; int ids_n = 0;
		induceSubgraph(u, ids, ids_n, rid, vp, Qe, t_degree, exists, pend, deleted, edgelist_pointer);
        if(ids_n >= Q) {
            // Temporary O(1) counting proxy: one subgraph triggers one count increment
            // Replace with ExactSearcher counting after performance testing
            ExactSearcher exact_solver(K, Q, ids_n, vp, count_Q);
            exact_solver.search();
            // count_Q++;
        }

        // Build I'' = G[N^+(u)] (exclude u and two-hop); reuse buffers and vp
        // {
        //     int *ids1 = Qv; int ids1_n = 0;
        //     //vp.clear();
        //     induceSubgraph1(u, ids1, ids1_n, rid, vp, Qe, t_degree, exists, pend, deleted, edgelist_pointer);
        //     if(ids1_n >= Q-1){
        //         ExactSearcher exact_solver2(K, Q, ids1_n, vp, count_Q);
        //         exact_solver2.search2();
        //     }
        // }
        Qv[0] = u; Qv_n = 1;
        m -= 2*peeling(n, linear_heap, Qv, Qv_n, Q-1-K, Qe, Q-K-2, tri_cnt, active_edgelist, active_edgelist_n, edge_list, edgelist_pointer, deleted, deg, pstart, pend, edges, exists);
	}

	delete linear_heap;
	delete[] t_degree;
	delete[] exists;
	delete[] rid;
	delete[] deg;
	delete[] edgelist_pointer;
	delete[] tri_cnt;
	delete[] active_edgelist;
	delete[] Qe;
	delete[] Qv;
	delete[] deleted;
	delete[] core;
	delete[] seq;
#ifdef _TEST_
    printf("#Size=%d\n#SearchTime=%.2f\n#TotalTime=%.2f\n", Q, double(tt.elapsed())/1000000, double(t.elapsed())/1000000);
#else
	printf("\tKDC Size: %d, Search Time: %.2f, Total Time: %.2f\n", Q, double(tt.elapsed())/1000000, double(t.elapsed())/1000000);
}
#endif

void Graph::load_graph_from_edgelist(int _n, const vector<pair<int,int> > &edge_list, int &n, int &m, int *degree, int *pstart, int *edges) {
	n = _n;
	m = (int)edge_list.size()*2;
	for(int i = 0; i < n; i++) degree[i] = 0;
	for(int i = 0;i < m/2;i ++) {
		assert(edge_list[i].first >= 0&&edge_list[i].first < n&&edge_list[i].second >= 0&&edge_list[i].second < n);
		degree[edge_list[i].first] ++;
		degree[edge_list[i].second] ++;
	}

	pstart[0] = 0;
	for(int i = 0;i < n;i ++) pstart[i+1] = pstart[i]+degree[i];
	for(int i = 0;i < m/2;i ++) {
		int a = edge_list[i].first, b = edge_list[i].second;
		edges[pstart[a]++] = b;
		edges[pstart[b]++] = a;
	}
	for(int i = 0;i < n;i ++) pstart[i] -= degree[i];
}

void Graph::extract_graph(int n, int m, int *degree, int *ids, int &ids_n, int *rid, vector<pair<int,int> > &vp, char *exists, int *pstart, int *pend, int *edges, char *deleted, int *edgelist_pointer) {
	ids_n = 0; vp.clear();
	for(int i=0; i<n; ++i){
		if(degree[i]){
			ids[ids_n] = i; rid[i] = ids_n++;
		}
	}
	for(int i = 0; i<ids_n ; i++) {
		int u = ids[i];
		for(int j = pstart[u];j < pend[u]; j++) if(!deleted[edgelist_pointer[j]] && u < edges[j]) {
			vp.push_back(make_pair(rid[u], rid[edges[j]]));
		}
	}
}

void Graph::extract_subgraph(int u, int *ids, int &ids_n, int *rid, vector<pair<int,int> > &vp, char *exists, int *pstart, int *pend, int *edges, char *deleted, int *edgelist_pointer) {
	ids_n = 0; vp.clear();
	ids[ids_n++] = u; exists[u] = 1; rid[u] = 0;
	int u_n = pstart[u];
	for(int i = pstart[u];i < pend[u];i ++) if(!deleted[edgelist_pointer[i]]) {
		edges[u_n] = edges[i]; edgelist_pointer[u_n++] = edgelist_pointer[i];
		int v = edges[i];
		rid[v] = ids_n; ids[ids_n++] = v; exists[v] = 1;
	}
	pend[u] = u_n;
	int old_size = ids_n;
	for(int i = 1;i < old_size;i ++) {
		u = ids[i];
		u_n = pstart[u];
		for(int j = pstart[u];j < pend[u];j ++) if(!deleted[edgelist_pointer[j]]) {
			edges[u_n] = edges[j]; edgelist_pointer[u_n++] = edgelist_pointer[j];
			int v = edges[j];
			if(exists[v]) continue;
			rid[v] = ids_n; ids[ids_n++] = v; exists[v] = 1;
		}
		pend[u] = u_n;
	}
	for(int i = 0;i < old_size;i ++) {
		u = ids[i];
		for(int j = pstart[u];j < pend[u];j ++) if(edges[j] > u) {
			vp.push_back(make_pair(rid[u], rid[edges[j]]));
		}
	}
	for(int i = old_size;i < ids_n;i ++) {
		u = ids[i];
		u_n = pstart[u];
		for(int j = pstart[u];j < pend[u];j ++) if(!deleted[edgelist_pointer[j]]) {
			edges[u_n] = edges[j]; edgelist_pointer[u_n++] = edgelist_pointer[j];
			if(edges[j] > u&&exists[edges[j]]) vp.push_back(make_pair(rid[u], rid[edges[j]]));
		}
		pend[u] = u_n;
	}
	for(int i = 0;i < ids_n;i ++) exists[ids[i]] = 0;
}

void Graph::induceSubgraph(int u, int *ids, int &ids_n, int *rid, vector<pair<int,int> > &vp, int *Qbuf, int* degree, char *exists, int *pend, char *deleted, int *edgelist_pointer) {
	vp.clear();
	ids_n = 0; ids[ids_n++] = u; exists[u] = 1;
	int u_n = pstart[u];
	for(int i = pstart[u];i < pend[u];i ++) if(!deleted[edgelist_pointer[i]]) {
		edges[u_n] = edges[i]; edgelist_pointer[u_n++] = edgelist_pointer[i];
		int v = edges[i];
		ids[ids_n++] = v; exists[v] = 2;
	}
	pend[u] = u_n;
	
    int Q_n = 0;
    for(int i = 1;i < ids_n;i ++) {
		u = ids[i];
		u_n = pstart[u];
		degree[u] = 0;
		for(int j = pstart[u];j < pend[u];j ++) if(!deleted[edgelist_pointer[j]]) {
			edges[u_n] = edges[j]; edgelist_pointer[u_n++] = edgelist_pointer[j];
			if(exists[edges[j]] == 2) ++ degree[u];
		}
		pend[u] = u_n;
        if(degree[u] + 2 + K < Q) Qbuf[Q_n++] = u;
	}
    for(int i = 0;i < Q_n;i ++) {
        u = Qbuf[i];
		exists[u] = 10;
        for(int j = pstart[u];j < pend[u];j ++) if(exists[edges[j]] == 2) {
            if( (--degree[edges[j]]) + 2 + K == Q) {
				assert(Q_n < m/2);
                Qbuf[Q_n++] = edges[j];
			}
		}
	}
	assert(Q_n <= ids_n);
    if(ids_n - Q_n + K < Q) {
		for(int i = 0;i < ids_n;i ++) exists[ids[i]] = 0;
		ids_n = 0;
		return ;
	}
	
	int nr_size = ids_n;
	for(int i = 1;i < nr_size;i ++) if(exists[ids[i]] == 2) {
		u = ids[i];
		for(int j = pstart[u];j < pend[u];j ++) {
			if(!exists[edges[j]]) {
				ids[ids_n++] = edges[j];
				exists[edges[j]] = 3;
				degree[edges[j]] = 1;
			}
			else if(exists[edges[j]] == 3) ++ degree[edges[j]];
		}
	}

#ifndef NDEBUG
	//printf("Entire list: ");
	//for(ui i = 0;i < nr_size;i ++) printf(" %u", ids[i]);
	//printf("\n");
#endif

	int new_size = 1;
    for(int i = 1;i < nr_size;i ++) {
        if(exists[ids[i]] == 10) exists[ids[i]] = 0;
        else ids[new_size++] = ids[i];
	}
#ifndef NDEBUG
    if(new_size + Q_n != nr_size) {
		printf("new_size: %u, Q_n: %u, nr_size: %u\n", new_size, Q_n, nr_size);
		printf("New list: ");
		for(int i = 0;i < new_size;i ++) printf(" %u", ids[i]);
		printf("\n");
		printf("Pruned list: ");
        for(int i = 0;i < Q_n;i ++) printf(" %u", Qbuf[i]);
		printf("\n");
	}
#endif
	assert(new_size + Q_n == nr_size);
	int old_nr_size = nr_size;
	nr_size = new_size;
    for(int i = old_nr_size;i < ids_n;i ++) {
        if(degree[ids[i]] + 2 + K - 1 < Q) exists[ids[i]] = 0;
        else ids[new_size++] = ids[i];
    }
	ids_n = new_size;
#ifndef NDEBUG
	assert(exists[ids[0]] == 1);
	for(int i = 1;i < nr_size;i ++) assert(exists[ids[i]] == 2);
	for(int i = nr_size;i < ids_n;i ++) assert(exists[ids[i]] == 3);
#endif

	//for(ui i = 0;i < ids_n;i ++) printf(" %u", ids[i]);
	//printf("\n");

	for(int i = 0;i < ids_n;i ++) {
		assert(exists[ids[i]]);
		rid[ids[i]] = i;
	}

	for(int i = 0;i < nr_size;i ++) {
		u = ids[i];
		for(int j = pstart[u];j < pend[u];j ++) if(exists[edges[j]]&&edges[j] > u) {
			assert(!deleted[edgelist_pointer[j]]);
			vp.push_back(make_pair(rid[u], rid[edges[j]]));
		}
	}
	for(int i = nr_size;i < ids_n;i ++) {
		u = ids[i];
		u_n = pstart[u];
		for(int j = pstart[u];j < pend[u];j ++) if(!deleted[edgelist_pointer[j]]) {
			edges[u_n] = edges[j]; edgelist_pointer[u_n++] = edgelist_pointer[j];
			if(edges[j] > u&&exists[edges[j]]) vp.push_back(make_pair(rid[u], rid[edges[j]]));
		}
		pend[u] = u_n;
	}
	for(int i = 0;i < ids_n;i ++) exists[ids[i]] = 0;
#ifndef NDEBUG
	for(int i = 0;i < n;i ++) assert(exists[i] == 0);
#endif
}

// Induce I'' subgraph: only one-hop neighbors of u (exclude u), no two-hop, build induced edges among them
void Graph::induceSubgraph1(int u, int *ids, int &ids_n, int *rid, vector<pair<int,int> > &vp, int *Qbuf, int* degree, char *exists, int *pend, char *deleted, int *edgelist_pointer) {
    vp.clear();
    ids_n = 0;
    // 1) collect one-hop neighbors of u as candidate set (mark as 2 like in induceSubgraph)
    for(int i = pstart[u]; i < pend[u]; ++i){
        if(!deleted[edgelist_pointer[i]]){
            int v = edges[i];
            if(!exists[v]){ exists[v] = 2; ids[ids_n++] = v; }
        }
    }
    // 2) compute internal degree within one-hop set
    for(int i=0;i<ids_n;++i){
        int x = ids[i];
        degree[x] = 0;
        for(int j = pstart[x]; j < pend[x]; ++j){
            if(!deleted[edgelist_pointer[j]]){
                int w = edges[j];
                if(exists[w] == 2) ++degree[x];
            }
        }
    }
    // 3) Q-based one-hop pruning and cascading: degree[x] + 2 + K < Q ⇒ remove
    int Q_n = 0;
    for(int i=0;i<ids_n;++i){
        int x = ids[i];
        if(degree[x] + 2 + K < Q) Qbuf[Q_n++] = x;
    }
    for(int qi=0; qi<Q_n; ++qi){
        int x = Qbuf[qi];
        if(exists[x] != 2) continue;
        exists[x] = 10; // mark delete
        for(int j = pstart[x]; j < pend[x]; ++j){
            if(!deleted[edgelist_pointer[j]]){
                int y = edges[j];
                if(exists[y] == 2){
                    if((--degree[y]) + 2 + K == Q){
                        // push neighbors that just hit boundary to re-check
                        Qbuf[Q_n++] = y;
                    }
                }
            }
        }
    }
    // 4) compact ids to keep exists==2; and early exit if remaining + K < Q
    int kept = 0;
    for(int i=0;i<ids_n;++i){
        if(exists[ids[i]] == 2) ids[kept++] = ids[i];
    }
    ids_n = kept;
    if(ids_n + K < Q-1){
        for(int i=0;i<kept;++i) exists[ids[i]] = 0;
        ids_n = 0; vp.clear();
        return;
    }
    // 5) build rid mapping for remaining one-hop set
    for(int i=0;i<ids_n;++i) rid[ids[i]] = i;
    // 6) add edges among remaining one-hop set (induced edges only)
    for(int i=0;i<ids_n;++i){
        int a = ids[i];
        for(int j = pstart[a]; j < pend[a]; ++j){
            if(!deleted[edgelist_pointer[j]]){
                int b = edges[j];
                if(exists[b] == 2){
                    int ia = rid[a], ib = rid[b];
                    if(a < b) vp.push_back(make_pair(ia, ib));
                }
            }
        }
    }
    // 7) clear marks for remaining nodes
    for(int i=0;i<ids_n;++i) exists[ids[i]] = 0;
}

void Graph::degen(int n, int *seq, int *core, int *pstart, int *edges, int *degree, char *vis, ListLinearHeap *heap, bool output) {
    // Compute degeneracy ordering and core numbers only
    int edgeCnt = 0;
    for(int i = 0;i < n;i++) degree[i] = pstart[i+1] - pstart[i], edgeCnt += degree[i];
    edgeCnt /= 2;

    int queue_n = 0, new_size = 0;
    int threshold = Q-1-K; if(threshold < 0) threshold = 0;
    for(int i = 0;i < n;i++) if(degree[i] < threshold) seq[queue_n ++] = i;
    for(int i = 0;i < queue_n;i ++) {
        int u = seq[i]; degree[u] = 0;
        for(int j = pstart[u];j < pstart[u+1];j ++) if(degree[edges[j]] > 0) {
            if((degree[edges[j]] --) == threshold) seq[queue_n ++] = edges[j];
            edgeCnt--;
        }
    }

    memset(vis, 0, sizeof(char)*n);
    for(int i = 0;i < n;i ++) {
        if(degree[i] >= threshold) seq[queue_n + (new_size ++)] = i;
        else vis[i] = 1, core[i] = 0;
    }

    if(new_size != 0) {
        heap->init(new_size, new_size-1, seq+queue_n, degree);
        int maxCore = 0;
        for(int i = 0;i < new_size;i ++) {
            int u, key; heap->pop_min(u, key);
            if(key > maxCore) maxCore = key; core[u] = maxCore;
            seq[queue_n + i] = u; vis[u] = 1;
            for(int j = pstart[u];j < pstart[u+1];j ++) if(vis[edges[j]] == 0) {
                heap->decrement(edges[j], 1);
            }
            edgeCnt -= key;
        }
    }
}

// in_mapping and out_mapping can be the same array
// note that core is not maintained, and is assumed to not be used anymore
void Graph::shrink_graph(int &n, int &m, int *peel_sequence, int *core, int *out_mapping, int *in_mapping, int *rid, int *pstart, int *edges) {
    int keep_core = Q-1-K; if(keep_core < 0) keep_core = 0;
    int cnt = 0;
    for(int i = 0;i < n;i ++) if(core[i] >= keep_core) {
        rid[i] = cnt;
        if(in_mapping == NULL) out_mapping[cnt] = i;
        else out_mapping[cnt] = in_mapping[i];
        ++ cnt;
    }

    if(cnt != n) {
        cnt = 0;
        int pos = 0;
        for(int i = 0;i < n;i ++) if(core[i] >= keep_core) {
            int t_start = pstart[i]; pstart[cnt] = pos;
            for(int j = t_start;j < pstart[i+1];j ++) if(core[edges[j]] >= keep_core) {
                edges[pos ++] = rid[edges[j]];
            }
            ++ cnt;
        }
        pstart[cnt] = pos;

        for(int i = 0;i < cnt;i ++) {
            peel_sequence[i] = rid[peel_sequence[n-cnt+i]];
        }

        n = cnt;
        m = pos;
    }

    printf("*** Core Shrink: n = %d, m = %d \n", n, m/2);
}

// orient graph and triangle counting
void Graph::oriented_triangle_counting(int n, int m, int *peel_sequence, int *pstart, int *pend, int *edges, int *tri_cnt, int *adj) {
	int *rid = adj;
	for(int i = 0;i < n;i ++) rid[peel_sequence[i]] = i;
	for(int i = 0;i < n;i ++) {
		int &end = pend[i] = pstart[i];
		for(int j = pstart[i];j < pstart[i+1];j ++) if(rid[edges[j]] > rid[i]) edges[end ++] = edges[j];
	}

#ifndef NDEBUG
	long long sum = 0;
	for(int i = 0;i < n;i ++) sum += pend[i] - pstart[i];
	// printf("%lld %lld\n", sum, m);
	assert(sum*2 == m);
#endif

	memset(adj, 0, sizeof(int)*n);
	long long cnt = 0;
	memset(tri_cnt, 0, sizeof(int)*m);
	for(int u = 0;u < n;u ++) {
		for(int j = pstart[u];j < pend[u];j ++) adj[edges[j]] = j+1;

		for(int j = pstart[u];j < pend[u];j ++) {
			int v = edges[j];
			for(int k = pstart[v];k < pend[v];k ++) if(adj[edges[k]]) {
				++ tri_cnt[j];
				++ tri_cnt[k];
				++ tri_cnt[adj[edges[k]]-1];
				++ cnt;
			}
		}

		for(int j = pstart[u];j < pend[u];j ++) adj[edges[j]] = 0;
	}
}

// reorganize the adjacency lists
// and sort each adjacency list to be in increasing order
void Graph::reorganize_oriented_graph(int n, int *tri_cnt, int *edge_list, int *pstart, int *pend, int *pend2, int *edges, int *edgelist_pointer, int *buf) {
	for(int i = 0;i < n;i ++) pend2[i] = pend[i];
	int pos = 0;
	for(int i = 0;i < n;i ++) {
		for(int j = pstart[i];j < pend[i];j ++) {
			tri_cnt[pos>>1] = edgelist_pointer[j]; edge_list[pos++] = i; edge_list[pos++] = edges[j];

			int &k = pend2[edges[j]];
			edgelist_pointer[k] = edgelist_pointer[j] = (pos>>1)-1;
			edges[k ++] = i;
		}
	}

#ifndef NDEBUG
	for(int i = 0;i < n;i ++) assert(pend2[i] == pstart[i+1]);
#endif

	for(int i = 0;i < n;i ++) {
		pend2[i] = pend[i];
		pend[i] = pstart[i];
	}
	for(int i = 0;i < n;i ++) {
		for(int j = pend2[i];j < pstart[i+1];j ++) {
			int &k = pend[edges[j]];
			edgelist_pointer[k] = edgelist_pointer[j];
			edges[k ++] = i;
		}
	}

	int *ids = pend2;
	for(int i = 0;i < n;i ++) {
		if(pend[i] == pstart[i]||pend[i] == pstart[i+1]) continue;
		int j = pstart[i], k = pend[i], pos = 0;
		while(j < pend[i]&&k < pstart[i+1]) {
			if(edges[j] < edges[k]) {
				ids[pos] = edges[j];
				buf[pos ++] = edgelist_pointer[j ++];
			}
			else {
				ids[pos] = edges[k];
				buf[pos ++] = edgelist_pointer[k ++];
			}
		}
		while(j < pend[i]) {
			ids[pos] = edges[j];
			buf[pos ++] = edgelist_pointer[j ++];
		}
		while(k < pstart[i+1]) {
			ids[pos] = edges[k];
			buf[pos ++] = edgelist_pointer[k ++];
		}
		for(int j = 0;j < pos;j ++) {
			edges[pstart[i] + j] = ids[j];
			edgelist_pointer[pstart[i] + j] = buf[j];
		}
	}
}


char Graph::find(int u, int w, int &b, int e, char *deleted, int &idx, int *edgelist_pointer, int *edges) {
	if(b >= e) return 0;

	while(b+1 < e) {
		idx = b + (e-b)/2;
		if(edges[idx] > w) e = idx;
		else b = idx;
	}

	if(edges[b] == w) {
		idx = edgelist_pointer[b];
		if(!deleted[idx]) return 1;
	}

	return 0;
}

// return the number of peeled edges
int Graph::peeling(int critical_vertex, ListLinearHeap *linear_heap, int *Qv, int &Qv_n, int d_threshold, int *Qe, int t_threshold, int *tri_cnt, int *active_edgelist, int &active_edgelist_n, int *edge_list, int *edgelist_pointer, char *deleted, int *degree, int *pstart, int *pend, int *edges, char *exists) {
	int Qe_n = 0;
#ifndef NO_TRUSS_PRUNE
	bool initialize_Qe=t_threshold>0;
	if(initialize_Qe) {
		int active_edgelist_newn = 0;
		for(int j = 0;j < active_edgelist_n;j ++) if(!deleted[active_edgelist[j]]) {
			if(tri_cnt[active_edgelist[j]] < t_threshold) Qe[Qe_n++] = active_edgelist[j];
			else active_edgelist[active_edgelist_newn ++] = active_edgelist[j];
		}
		active_edgelist_n = active_edgelist_newn;
	}
#endif

	//printf("%lu\n", Qe_n);

	int deleted_edges_n = 0;
	int Qv_idx = 0;
	while(Qv_idx < Qv_n || Qe_n) {
		if(Qe_n == 0) {
			//printf("hit\n");
			int u = Qv[Qv_idx ++]; // delete u from the graph due to have a degree < d_threshold
			int u_n = pstart[u];
			for(int k = pstart[u];k < pend[u];k ++) if(!deleted[edgelist_pointer[k]]) {
				edges[u_n] = edges[k]; edgelist_pointer[u_n++] = edgelist_pointer[k];
				exists[edges[k]] = 1;
			}
			pend[u] = u_n;

			for(int k = pstart[u];k < pend[u];k ++) deleted[edgelist_pointer[k]] = 1;
			deleted_edges_n += pend[u] - pstart[u];
			degree[u] = 0;
			if(linear_heap != NULL) linear_heap->del(u);
			//printf("Removed %u\n", u);

			for(int k= pstart[u];k < pend[u];k ++) {
				int v = edges[k];
				int v_n = pstart[v];
				for(int x = pstart[v];x < pend[v];x ++) if(!deleted[edgelist_pointer[x]]) {
					edges[v_n] = edges[x]; edgelist_pointer[v_n++] = edgelist_pointer[x];
					if(edges[x] > v&&exists[edges[x]]) {
						if( (tri_cnt[edgelist_pointer[x]]--) == t_threshold) Qe[Qe_n++] = edgelist_pointer[x];
					}
				}
				pend[v] = v_n;

				if( (degree[v]--) == d_threshold) {
					Qv[Qv_n++] = v;
					if(v == critical_vertex) {
						for(int k = pstart[u];k < pend[u];k ++) exists[edges[k]] = 0;
						return 0;
					}
				}
				if(linear_heap != NULL) linear_heap->decrement(v, 1);
			}

			for(int k = pstart[u];k < pend[u];k ++) exists[edges[k]] = 0;
		}
#ifdef NO_TRUSS_PRUNE
		Qe_n = 0;
#endif
		for(int j = 0;j < Qe_n;j ++) {
			int idx = Qe[j];
			int u = edge_list[idx<<1], v = edge_list[(idx<<1)+1];
			int tri_n = tri_cnt[idx];
			//printf("remove %u %u\n", u, v);
			deleted[idx] = 1;
			if( (degree[u] --) == d_threshold) {
				Qv[Qv_n++] = u;
				if(u == critical_vertex) return 0;
			}
			if( (degree[v] --) == d_threshold) {
				Qv[Qv_n++] = v;
				if(v == critical_vertex) return 0;
			}
			//printf("before\n");
			if(linear_heap != NULL) {
				linear_heap->decrement(u, 1);
				linear_heap->decrement(v, 1);
			}
			//printf("after\n");
			deleted_edges_n ++;
			
			if(degree[u] < degree[v]) swap(u,v);
			//printf("here\n");

			if(degree[u] > degree[v]*2) { // binary search
			//if(false) {
				int v_n = pstart[v], start = pstart[u];
				for(int k = pstart[v];k < pend[v];k ++) if(!deleted[edgelist_pointer[k]]) {
					edges[v_n] = edges[k]; edgelist_pointer[v_n++] = edgelist_pointer[k];

					if(tri_n&&find(u, edges[k], start, pend[u], deleted, idx, edgelist_pointer, edges)) {
						-- tri_n;
						if( (tri_cnt[idx]--) == t_threshold) Qe[Qe_n++] = idx;
						if( (tri_cnt[edgelist_pointer[k]]--) == t_threshold) Qe[Qe_n++] = edgelist_pointer[k];
					}
				}
				pend[v] = v_n;
				assert(tri_n == 0);
			}
			else { // sorted_merge
				int ii = pstart[u], jj = pstart[v];
				int u_n = pstart[u], v_n = pstart[v];

				while(true) {
					while(ii < pend[u]&&deleted[edgelist_pointer[ii]]) ++ ii;
					while(jj < pend[v]&&deleted[edgelist_pointer[jj]]) ++ jj;
					if(ii >= pend[u]||jj >= pend[v]) break;

					if(edges[ii] == edges[jj]) {
						edges[u_n] = edges[ii]; edgelist_pointer[u_n++] = edgelist_pointer[ii];
						edges[v_n] = edges[jj]; edgelist_pointer[v_n++] = edgelist_pointer[jj];

						if( (tri_cnt[edgelist_pointer[ii]]--) == t_threshold) Qe[Qe_n++] = edgelist_pointer[ii];
						if( (tri_cnt[edgelist_pointer[jj]]--) == t_threshold) Qe[Qe_n++] = edgelist_pointer[jj];

						++ ii;
						++ jj;
					}
					else if(edges[ii] < edges[jj]) {
						edges[u_n] = edges[ii]; edgelist_pointer[u_n++] = edgelist_pointer[ii];
						++ ii;
					}
					else {
						edges[v_n] = edges[jj]; edgelist_pointer[v_n++] = edgelist_pointer[jj];
						++ jj;
					}
				}
				while(ii < pend[u]) {
					if(!deleted[edgelist_pointer[ii]]) {
						edges[u_n] = edges[ii];
						edgelist_pointer[u_n++] = edgelist_pointer[ii];
					}
					++ ii;
				}
				while(jj < pend[v]) {
					if(!deleted[edgelist_pointer[jj]]) {
						edges[v_n] = edges[jj];
						edgelist_pointer[v_n++] = edgelist_pointer[jj];
					}
					++ jj;
				}
				pend[u] = u_n; pend[v] = v_n;
			}
		}
		Qe_n = 0;
	}
	return deleted_edges_n;
}


