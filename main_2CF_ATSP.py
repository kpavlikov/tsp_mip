from time import *
from mip import Model, xsum, BINARY, minimize
from TSP_utilities import *
#========================================================================================================
def Two_CF_ATSP(folder, filename, n, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit):
    V = set(range(n))
    #Arcs = [(i, j) for (i, j) in product(V, V) if i != j]
    Edges = [(i, j) for (i, j) in product(V, V) if i < j]
    Edges_no_depot = [(i, j) for (i, j) in product(V - {0}, V - {0}) if i < j]
    d = read_instance(folder, filename, n, symmetry_flag=False)
    print(d)
    
    #model = Model(solver_name=CBC)
    model = Model(solver_name=GRB)
    model.verbose = 0
    x = {}
    # variables indicating if edge {i, j} is used in the route or not
    for (i, j) in Edges:
        x[i, j] = model.add_var(ub=1.0)
    # constraint: each city degree constraints
    for i in V:
        model += xsum(x[i, j] for j in V - {i} if i < j) + xsum(x[j, i] for j in V - {i} if j < i) == 2
    f = {}
    r = {}
    for i in V - {0}:
        f[0, i] = model.add_var()
        r[0, i] = model.add_var()
    for (i, j) in Edges_no_depot:
        f[i, j] = model.add_var()
        f[j, i] = model.add_var()
        r[i, j] = model.add_var()
        r[j, i] = model.add_var()
    if mode == 'm':
        for i in V - {0}:
            model += xsum(r[j, i] for j in V - {i}) == 1 - x[0, i] + xsum(r[i, j] for j in V - {0, i})
            if OD:
                model += (n - 3) * f[0, i] + xsum(f[j, i] for j in V - {0, i}) == 1 - x[0, i] + xsum(f[i, j] for j in V - {0, i})
                model += (n - 3) * f[0, i] + r[0, i] == (n - 3) * x[0, i]
            else:
                model += xsum(f[j, i] for j in V - {i}) == 1 - x[0, i] + xsum(f[i, j] for j in V - {0, i})
                model += f[0, i] + r[0, i] == (n - 3) * x[0, i]
        for (i, j) in Edges_no_depot:
            model += f[i, j] + f[j, i] + r[i, j] + r[j, i] == (n - 3) * x[i, j]
        if OD:
            obj = xsum(d[0, i] * f[0, i] * (n - 3) for i in V - {0})
        else:
            obj = xsum(d[0, i] * f[0, i] for i in V - {0})
        obj = obj + xsum(d[i, 0] * r[0, i] for i in V - {0})
        obj = obj + xsum(d[i, j] * (f[i, j] + r[j, i]) + d[j, i] * (f[j, i] + r[i, j]) for (i, j) in Edges_no_depot)
        obj = obj / (n - 3)
    else:
        for i in V - {0}:
            model += xsum(r[j, i] for j in V - {i}) == 1 + xsum(r[i, j] for j in V - {0, i})
            if OD:
                model += (n - 1) * f[0, i] + xsum(f[j, i] for j in V - {0, i}) == 1 + xsum(f[i, j] for j in V - {0, i})
                model += (n - 1) * f[0, i] + r[0, i] == (n - 1) * x[0, i]
            else:
                model += xsum(f[j, i] for j in V - {i}) == 1 + xsum(f[i, j] for j in V - {0, i})
                model += f[0, i] + r[0, i] == (n - 1) * x[0, i]
        for (i, j) in Edges_no_depot:
            model += f[i, j] + f[j, i] + r[i, j] + r[j, i] == (n - 1) * x[i, j]
        if OD:
            obj = xsum(d[0, i] * f[0, i] * (n - 1) for i in V - {0})
        else:
            obj = xsum(d[0, i] * f[0, i] for i in V - {0})
        obj = obj + xsum(d[i, 0] * r[0, i] for i in V - {0})
        obj = obj + xsum(d[i, j] * (f[i, j] + r[j, i]) + d[j, i] * (f[j, i] + r[i, j]) for (i, j) in Edges_no_depot)
        obj = obj / (n - 1)
    # objective function: minimize the total distance
    model.objective = minimize(obj)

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
        if LKH_start:
            solution = np.loadtxt(folder + '/' + filename + '_solution.txt')
            if len(solution) > 1:
                UB = solution[0]
                if mode == 'm':
                    model.start = [(f[round(solution[k]) - 1, round(solution[k + 1]) - 1], n - k - 1) for k in V - {0, 1}]
                else:
                    model.start = [(f[round(solution[k]) - 1, round(solution[k + 1]) - 1], n - k) for k in V - {0, 1}]
        else:
            UB = sum(d[k, k + 1] for k in V - {n - 1}) + d[n - 1, 0]
            if mode == 'm':
                model.start = [(f[k - 1, k], n - k - 1) for k in V - {0, 1}]
            else:
                model.start = [(f[k - 1, k], n - k) for k in V - {0, 1}]
        print('UB: ', UB)
        eliminate_variables(model, x, UB)

        for (i, j) in Edges_no_depot:
            x[i, j].__setattr__('var_type', BINARY)
        if OD:
            for i in V - {0}:
                f[0, i].__setattr__('var_type', BINARY)
        else:
            for i in V - {0}:
                x[0, i].__setattr__('var_type', BINARY)
        
        # MIP output enable below
        #model.verbose = 1
        model.max_mip_gap = 0.0
        model.max_mip_gap_abs = 0.99
        model.optimize(timelimit)
    print('Instance: ', filename)
    print('2CF ATSP, OD=' + str(OD) + ', Mode=' + mode + ' status: %s route length %g' % (model.status, model.objective_value))
    print('CPU: ', round(time() - start_time, 1))
    if not relax:
        print('Gap: ', round(100 * model.gap, 2))
    print()
#========================================================================================================
def main_ATSP():
    relax = False
    add_root_node_cuts = True
    timelimit = 7200
    LKH_start = True
    mode = 'm'
    OD = False
    Two_CF_ATSP('realfiles', 'dc112', 112, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc126', 126, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc134', 134, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc176', 176, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc188', 188, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc563', 563, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc849', 849, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc895', 895, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
    Two_CF_ATSP('realfiles', 'dc932', 932, relax, mode, OD, add_root_node_cuts, LKH_start, timelimit)
#========================================================================================================
if __name__ == "__main__":
    main_ATSP()