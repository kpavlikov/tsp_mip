from time import *
import numpy as np
from itertools import product
from mip import Model, xsum, BINARY, minimize, ConstrsGenerator, CutPool
from TSP_utilities import *
#========================================================================================================
class DFJIncumbentCutGenerator_ATSP(ConstrsGenerator):
    """Class to generate lazy cuts for the TSP"""
    def __init__(self, x, n):
        self.x, self.n = x, n
    def generate_constrs(self, model: Model, depth: int = 0, npass: int = 0):
        x, n, G = model.translate(self.x), self.n, nx.Graph()
        for (u, v) in x.keys():
            if u < v:
                if x[u, v].x + x[v, u].x > 0.5:
                    G.add_edge(u, v)
        for conn_comp in nx.connected_components(G):
            if len(conn_comp) <= n / 2:
                S = conn_comp
            else:    
                S = set(range(0, n)).difference(S)            
            model += xsum(x[i, j] for (i, j) in product(S, S) if i != j) <= len(S) - 1
#========================================================================================================
class DFJCutGenerator_ATSP(ConstrsGenerator):
    """Class to generate cutting planes for the TSP"""
    def __init__(self, x):
        self.x = x
    def generate_constrs(self, model: Model, depth: int = 0, npass: int = 0):
        x, cp, G = model.translate(self.x), CutPool(), nx.Graph()
        subtours = find_DFJ_cuts(x, symmetric_flag=False)
        for subtour in subtours:
            cut = xsum(x[i, j] for (i, j) in product(subtour, subtour) if i != j) <= len(subtour) - 1
            cp.add(cut)
        for cut in cp.cuts:
            model += cut
#========================================================================================================
def DFJ_BnC_ATSP(folder, filename, n, relax, add_root_node_cuts, LKH_start, timelimit):
    V = set(range(n))
    Arcs = [(i, j) for (i, j) in product(V, V) if i != j]
    d = read_instance(folder, filename, n, symmetry_flag=False)
    print(d)
    
    #model = Model(solver_name=CBC)
    model = Model(solver_name=GRB)
    model.verbose = 0
    # variables indicating if arc (i, j) is used in the route or not
    x = {}
    for (i, j) in Arcs:
        x[i, j] = model.add_var()
    # constraint: each city degree constraints
    for i in V:
        model += xsum(x[i, j] for j in V - {i}) == 1
        model += xsum(x[j, i] for j in V - {i}) == 1
    # objective function: minimize the total distance
    model.objective = minimize(xsum(d[i, j] * x[i, j] for (i, j) in Arcs))

    if add_root_node_cuts:
        start_time = time()
        model.optimize()
        print('Original TSP bound: ', round(model.objective_value, 2))
        need_to_run_DFJ_separation = True
        cuts_counter = 0
        while need_to_run_DFJ_separation:
            subtours = find_DFJ_cuts(x, symmetric_flag=False)
            if len(subtours) == 0:
                need_to_run_DFJ_separation = False
                remove_nonbinding_DFJ_cuts(model, cuts_counter)
            else:
                for subtour in subtours:
                    cuts_counter += 1
                    model += xsum(x[i, j] for (i, j) in product(subtour, subtour) if i != j) <= len(subtour) - 1, 'DFJ_'+str(cuts_counter)
                model.optimize()
                print('New TSP bound: ', round(model.objective_value, 2), '  ', round(time() - start_time, 1), ' sec. # cuts: ', cuts_counter)
    else:
        model.optimize()
    start_time = time()
    if not relax:
        UB = add_starting_solution(model, x, n, d, folder, filename, LKH_start, symmetry_flag=False)
        eliminate_variables(model, x, UB)
        make_binary(x)
        
        # turn on the output generation below
        #model.verbose = 1
        model.max_mip_gap = 0.0
        model.max_mip_gap_abs = 0.99
        model.cuts_generator = DFJCutGenerator_ATSP(x)
        model.lazy_constrs_generator = DFJIncumbentCutGenerator_ATSP(x, n)
        model.optimize(timelimit)
    print('Instance: ', filename)
    print('DFJ BnC status: %s route length %g' % (model.status, sum(d[i, j] * x[i, j].x for (i, j) in Arcs)))
    print('CPU: ', round(time() - start_time, 1))
    if not relax:
        print('Gap: ', round(100 * model.gap, 2))
    print()
#========================================================================================================
def main_ATSP():
    relax = False
    add_root_node_cuts = True
    LKH_start = True
    timelimit = 7200
    DFJ_BnC_ATSP('realfiles', 'dc112', 112, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc126', 126, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc134', 134, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc176', 176, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc188', 188, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc563', 563, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc849', 849, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc895', 895, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_ATSP('realfiles', 'dc932', 932, relax, add_root_node_cuts, LKH_start, timelimit)
#========================================================================================================
if __name__ == "__main__":
    main_ATSP()