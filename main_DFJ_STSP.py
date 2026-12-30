from time import *
from mip import Model, xsum, BINARY, minimize, ConstrsGenerator, CutPool
from TSP_utilities import *
#========================================================================================================
class DFJIncumbentCutGenerator_STSP(ConstrsGenerator):
    """Class to generate lazy cuts for the TSP"""
    def __init__(self, x, n):
        self.x, self.n = x, n
    def generate_constrs(self, model: Model, depth: int = 0, npass: int = 0):
        x, n, G = model.translate(self.x), self.n, nx.Graph()
        for (u, v) in x.keys():
            if x[u, v].x > 0.5:
                G.add_edge(u, v)
        for conn_comp in nx.connected_components(G):
            if len(conn_comp) <= n / 2:
                S = conn_comp
            else:    
                S = set(range(0, n)).difference(S)            
            model += xsum(x[i, j] for (i, j) in product(S, S) if i < j) <= len(S) - 1
#========================================================================================================
class DFJCutGenerator_STSP(ConstrsGenerator):
    """Class to generate cutting planes for the TSP"""
    def __init__(self, x):
        self.x = x
    def generate_constrs(self, model: Model, depth: int = 0, npass: int = 0):
        x, cp, G = model.translate(self.x), CutPool(), nx.Graph()
        subtours = find_DFJ_cuts(x, symmetric_flag=True)
        for subtour in subtours:
            cut = xsum(x[i, j] for (i, j) in product(subtour, subtour) if i < j) <= len(subtour) - 1
            cp.add(cut)
        for cut in cp.cuts:
            model += cut
#========================================================================================================
def DFJ_BnC_STSP(folder, filename, n, relax, add_root_node_cuts, LKH_start, timelimit):
    V = set(range(n))
    Edges = [(i, j) for (i, j) in product(V, V) if i < j]
    d = read_instance(folder, filename, n, symmetry_flag=True)
    print(d)
    
    #model = Model(solver_name=CBC)
    model = Model(solver_name=GRB)
    model.verbose = 0
    # binary variables indicating if edge {i, j} is used in the route or not
    x = {}
    for (i, j) in Edges:
        x[i, j] = model.add_var(ub=1.0)
    # constraint: each city degree constraint
    for i in V:
        model += xsum(x[i, j] for j in V - {i} if i < j) + xsum(x[j, i] for j in V - {i} if j < i) == 2
    # objective function: minimize the total distance
    model.objective = minimize(xsum(d[i, j] * x[i, j] for (i, j) in Edges))

    if add_root_node_cuts:
        start_time = time()
        model.optimize()
        print('Original TSP bound: ', round(model.objective_value, 2))
        need_to_run_DFJ_separation = True
        cuts_counter = 0
        while need_to_run_DFJ_separation:
            subtours = find_DFJ_cuts(x, symmetric_flag=True)
            if len(subtours) == 0:
                need_to_run_DFJ_separation = False
                remove_nonbinding_DFJ_cuts(model, cuts_counter)
            else:
                for subtour in subtours:
                    cuts_counter += 1
                    model += xsum(x[i, j] for (i, j) in product(subtour, subtour) if i < j) <= len(subtour) - 1, 'DFJ_'+str(cuts_counter)
                model.optimize()
                print('New TSP bound: ', round(model.objective_value, 2), '  ', round(time() - start_time, 1), ' sec. # cuts: ', cuts_counter)
    else:
        model.optimize()
    start_time = time()
    if not relax:
        UB = add_starting_solution(model, x, n, d, folder, filename, LKH_start, symmetry_flag=True)
        eliminate_variables(model, x, UB)
        make_binary(x)
        
        # enable MIP output below
        #model.verbose = 1
        model.max_mip_gap = 0.0
        model.max_mip_gap_abs = 0.99
        model.cuts_generator = DFJCutGenerator_STSP(x)
        model.lazy_constrs_generator = DFJIncumbentCutGenerator_STSP(x, n)
        model.optimize(timelimit)
    print('Instance: ', filename)
    print('DFJ BnC status: %s route length %g' % (model.status, model.objective_value))
    print('CPU: ', round(time() - start_time, 1))
    if not relax:
        print('Gap: ', round(100 * model.gap, 2))
    print()
#========================================================================================================
def main_STSP():
    relax = False
    LKH_start = True
    timelimit = 7200
    add_root_node_cuts = True
    DFJ_BnC_STSP('Symmetric', 'ch130', 130, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'xqf131', 131, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'qa194', 194, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'xqg237', 237, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'a280', 280, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'pma343', 343, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'd493', 493, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'rat575', 575, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'd657', 657, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'rat783', 783, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'LU980', 980, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'pr1002', 1002, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'U1060', 1060, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'vm1084', 1084, relax, add_root_node_cuts, LKH_start, timelimit)
    DFJ_BnC_STSP('Symmetric', 'pcb1173', 1173, relax, add_root_node_cuts, LKH_start, timelimit)
#========================================================================================================
if __name__ == "__main__":
    main_STSP()