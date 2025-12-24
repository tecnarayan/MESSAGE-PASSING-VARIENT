import json
import heapq
import math
from itertools import product


########################################################################

# Do not install any external packages. You can only use Python's default libraries such as:
# json, math, itertools, collections, functools, random, heapq, etc.

########################################################################

def number_to_binary_vector(number, length):
    binary_string = bin(number)[2:]  # Convert number to binary string and remove the '0b' prefix
    binary_string = binary_string.zfill(length)  # Pad the binary string with leading zeros to match the desired length
    return [int(bit) for bit in binary_string]  # Convert the binary string to a list of integers


class Factor:
    def __init__(self, variables, potentials):
        """
        Initialize the Clique class with the variables and potentials.
        
        Parameters:
        -----------
        variables : list
            The variables in the clique.
        
        potentials : dict
            The potentials associated with the clique.
        
        What to do here:
        ----------------
        - Store the variables and potentials for the clique.
        """
        self.variables = set(variables)
        self.potentials = potentials  ## list of potential values, eg. assignment xixjxk = 0,1,0 access as potentials[decimal(0b010)]

    def get_value(self, assignment):
        ## aasume that assignment is a dictioanry where key is the variable and value is the assignment
        ## eg. assignment = {0: 1, 1: 0, 2: 1}
        ## it is possible that some variables in the assignment are not in the clique, so we need to ignore them

        ## so thats it, assume that no missing variables are there

        ## we need to convert the assignment to a decimal number
        idx = 0
        for var in self.variables:
            idx = idx*2 + assignment[var]
        return self.potentials[idx]
    def set_value(self, assignment, value):
        idx = 0
        for var in self.variables:
            idx = idx*2 + assignment[var]
        self.potentials[idx] = value


class Inference:
    def __init__(self, data):
        """
        Initialize the Inference class with the input data.
        
        Parameters:
        -----------
        data : dict
            The input data containing the graphical model details, such as variables, cliques, potentials, and k value.
        
        What to do here:
        ----------------
        - Parse the input data and store necessary attributes (e.g., variables, cliques, potentials, k value).
        - Initialize any data structures required for triangulation, junction tree creation, and message passing.
        
        Refer to the sample test case for the structure of the input data.
        """
        self.cliques = []
        self.variables = list(range(data['VariablesCount']))
        self.var_cliques = [set() for _ in range(data['VariablesCount'])]
        self.adjacency_list = [set() for _ in range(data['VariablesCount'])]
        self.clique_sum_messages = None
        # self.var_cliques_special = [set() for _ in range(data['VariablesCount'])]
        for i in range(len(data['Cliques and Potentials'])):
            # clique_size = data['Cliques and Potentials'][i]['clique_size']
            clique_vars = data['Cliques and Potentials'][i]['cliques']
            for x in clique_vars:
                self.var_cliques[x].add(i)
            # y = max(list(clique_vars))
            # self.var_cliques_special[y].add(i)
            for z in clique_vars:
                for w in clique_vars:
                    if z != w:
                        self.adjacency_list[z].add(w)
            potentials = data['Cliques and Potentials'][i]['potentials'] ## list of potential values, eg. assignment xixjxk = 0,1,0 access as potentials[decimal(0b010)]
            self.cliques.append(Factor(clique_vars, potentials))
        self.k = data['k value (in top k)']

    def backward_msg_passing(self, clique, parent = -1, visited = set()):
        ## clique is the index of the maximal clique in the maximal cliques list
        # print(f"Backward msg passing from {clique}")
        visited.add(clique)
        print(f"Backward msg passing called for {clique} with parent {parent}")
        for neighbour in self.clique_max_adjacency_list[clique]:
            if neighbour != parent:
                self.backward_msg_passing(neighbour, clique, visited)
                vars_to_be_eliminated = self.cliques_max[neighbour] - self.cliques_max[clique]
                vars_to_be_preserved = self.cliques_max[neighbour].intersection(self.cliques_max[clique])
                print(f"Backward msg passing from {neighbour} to {clique}")
                self.clique_sum_messages[clique][neighbour] = Factor(vars_to_be_preserved, [0 for _ in range(2**len(vars_to_be_preserved))])
                for count_preserve in range(len(self.clique_sum_messages[clique][neighbour].potentials)):
                    # convert count_preserve to dictionary of assignments using zip
                    assignment_preserve = dict(zip(sorted(list(vars_to_be_preserved)), number_to_binary_vector(count_preserve, len(vars_to_be_preserved))))
                    # print(assignment_preserve)
                    sum = 0
                    for count_eliminate in range(2**len(vars_to_be_eliminated)):
                        assignment_eliminate = dict(zip(sorted(list(vars_to_be_eliminated)), number_to_binary_vector(count_eliminate, len(vars_to_be_eliminated))))
                        # print(assignment_eliminate)
                        assignment = {**assignment_preserve, **assignment_eliminate}
                        # print(assignment)
                        prod = 1
                        for neighbour_ in self.clique_max_adjacency_list[neighbour]:
                            if neighbour_ != clique:
                                prod *= self.clique_sum_messages[neighbour][neighbour_].get_value(assignment)
                        # the clique potentials now
                        for pot in self.clique_max_potentials[neighbour]:
                            prod *= self.cliques[pot].get_value(assignment)
                        sum += prod
                    self.clique_sum_messages[clique][neighbour].set_value(assignment_preserve, sum)
        # print(f"Backward msg passing from {clique} done")

            
    def forward_msg_passing(self, clique, parent = -1, visited = set()):
        ## clique is the index of the maximal clique in the maximal cliques list
        visited.add(clique)
        for neighbour in self.clique_max_adjacency_list[clique]:
            if neighbour != parent:
                vars_to_be_eliminated = self.cliques_max[clique] - self.cliques_max[neighbour]
                vars_to_be_preserved = self.cliques_max[clique].intersection(self.cliques_max[neighbour])
                print(f"Forward msg passing from {clique} to {neighbour}")
                self.clique_sum_messages[neighbour][clique] = Factor(vars_to_be_preserved, [0 for _ in range(2**len(vars_to_be_preserved))])
                for count_preserve in range(len(self.clique_sum_messages[clique][neighbour].potentials)):
                    # convert count_preserve to dictionary of assignments using zip
                    assignment_preserve = dict(zip(sorted(list(vars_to_be_preserved)), number_to_binary_vector(count_preserve, len(vars_to_be_preserved))))
                    # print(assignment_preserve)
                    sum = 0
                    for count_eliminate in range(2**len(vars_to_be_eliminated)):
                        assignment_eliminate = dict(zip(sorted(list(vars_to_be_eliminated)), number_to_binary_vector(count_eliminate, len(vars_to_be_eliminated))))
                        # print(assignment_eliminate)
                        assignment = {**assignment_preserve, **assignment_eliminate}
                        # print(assignment)
                        prod = 1
                        for neighbour_ in self.clique_max_adjacency_list[clique]:
                            if neighbour_ != neighbour:
                                prod *= self.clique_sum_messages[clique][neighbour_].get_value(assignment)
                        # the clique potentials now
                        for pot in self.clique_max_potentials[clique]:
                            prod *= self.cliques[pot].get_value(assignment)
                        sum += prod
                    self.clique_sum_messages[neighbour][clique].set_value(assignment_preserve, sum)
                self.forward_msg_passing(neighbour, clique, visited)

    def check_simplicial(self, var):
        for i in self.adjacency_list[var]:
            if i in self.eliminated:
                continue
            for j in self.adjacency_list[var]:
                if j > i and j not in self.eliminated:
                    if j not in self.adjacency_list[i]:
                        return False
        return True

    def find_simplicial_vertex(self):
        for i in range(len(self.variables)):
            if i not in self.eliminated and self.check_simplicial(i):
                return i
        return -1
    
    def get_min_degree_vertex(self):
        min_degree = float('inf')
        min_vertex = -1
        for i in range(len(self.variables)):
            if i not in self.eliminated:
                degree = 0
                for j in self.adjacency_list[i]:
                    if j not in self.eliminated:
                        degree += 1
                if degree < min_degree:
                    min_degree = degree
                    min_vertex = i
        return min_vertex


    def make_simplicial(self, var):
        for i in self.adjacency_list[var]:
            if i in self.eliminated:
                continue
            for j in self.adjacency_list[var]:
                if j > i and j not in self.eliminated:
                    self.adjacency_list[i].add(j)
                    self.adjacency_list[j].add(i)


    def triangulate_and_get_cliques(self):
        """
        Triangulate the undirected graph and extract the maximal cliques.
        
        What to do here:
        ----------------
        - Implement the triangulation algorithm to make the graph chordal.
        - Extract the maximal cliques from the triangulated graph.
        - Store the cliques for later use in junction tree creation.

        Refer to the problem statement for details on triangulation and clique extraction.
        """
        self.cliques_max = [] ## list of maximal cliques
        self.peo = []       ## perfect elimination order
        self.eliminated = set()     ## set of eliminated vertices
        while len(self.eliminated) < len(self.variables):
            simplicial_vertex = self.find_simplicial_vertex()
            if simplicial_vertex == -1:
                simplicial_vertex = self.get_min_degree_vertex()
                self.make_simplicial(simplicial_vertex)
            clique = set([simplicial_vertex])
            for i in self.adjacency_list[simplicial_vertex]:
                if i not in self.eliminated:
                    clique.add(i)
            
            # the above is faulty, one of the nodes in adj list of simplicial vertex may be eliminated
            # so we need to check if the node is eliminated or not
            ## check if clique is maximal
            is_maximal = True
            ## check if clique is a subset of any other clique in cliques list
            for c in self.cliques_max:
                if clique.issubset(c):
                    is_maximal = False
                    break
            if is_maximal:
                self.cliques_max.append(clique)
            self.eliminated.add(simplicial_vertex)
            self.peo.append(simplicial_vertex)
        ## graph is triangulated right now


    





    def get_junction_tree(self):
        """
        Construct the junction tree from the maximal cliques.
        
        What to do here:
        ----------------
        - Create a junction tree using the maximal cliques obtained from the triangulated graph.
        - Ensure the junction tree satisfies the running intersection property.
        - Store the junction tree for later use in message passing.

        Refer to the problem statement for details on junction tree construction.
        """
        peo_rev = self.peo[::-1]
        self.temp_clique_max_adjacency_list = []
        self.temp_max_cliques = [] ### this is to simulate reverse elimination and inductively add edges to form the junction tree using the simplicial vertex property
        ## we will inductively build over the juntion tree 
        visited = set()
        for idx, x in enumerate(peo_rev):
            if idx == 0:
                # we push a single clique in th  temp_max_cliques
                # base case
                self.temp_max_cliques.append(set([x]))
                self.temp_clique_max_adjacency_list.append(set())
            else:
                ## here, we know that x is simplicial, so neighbours form a clique
                ## 2 cases
                ## if temp_max_cliques contains a clique = neighbours, then we add x to that clique, and no changes to adj list
                ## as this is a reverse elimination order of addition, we know that the neighbours are already in the junction tree
                ## so other case would be that if neighbours are subset of a clique in temp_max_cliques, then we add a new clique to temp_max_cliques, and an edge between the new clique and the clique in temp_max_cliques which we found to be a superset of the neighbours

                #checking if neighbours are equal to a clique in temp_max_cliques
                found = False
                index = -1
                for idx_, y in enumerate(self.temp_max_cliques):
                    print(set(peo_rev[:idx]))
                    nbrs = set(peo_rev[:idx]).intersection(self.adjacency_list[x])
                    print(f"Checking if {y} is equal to {nbrs}")
                    if y == set(nbrs):
                        self.temp_max_cliques[idx_].add(x)
                        print(f"Expanding {idx_} clique with {x}")
                        found = True
                        index = idx_
                        break
                if not found:   
                    # append neighbours+{x} to temp_max_cliques
                    self.temp_clique_max_adjacency_list.append(set())
                    index = len(self.temp_max_cliques)
                    for idx_, y in enumerate(self.temp_max_cliques):
                        if y.issuperset(nbrs):
                            self.temp_clique_max_adjacency_list[index].add(idx_)
                            self.temp_clique_max_adjacency_list[idx_].add(index)
                            print(f"Adding edge between {index} and {idx_}")
                            break                           
                    self.temp_max_cliques.append(nbrs.union({x}))
            visited.add(x)



        ## junction tree is created
        self.clique_max_adjacency_list = self.temp_clique_max_adjacency_list.copy()
        for idx, x in enumerate(self.temp_clique_max_adjacency_list):
            print(f"Junction tree adjacency list for {idx} is {x} {type(self.temp_clique_max_adjacency_list[idx])}")
        self.cliques_max = self.temp_max_cliques.copy()
        for idx, x in enumerate(self.temp_max_cliques):
            print(f"Junction tree clique {idx} is {x}")

            

    def assign_potentials_to_cliques(self):
        """
        Assign potentials to the cliques in the junction tree.
        
        What to do here:
        ----------------
        - Map the given potentials (from the input data) to the corresponding cliques in the junction tree.
        - Ensure the potentials are correctly associated with the cliques for message passing.
        
        Refer to the sample test case for how potentials are associated with cliques.
        """
        self.clique_max_potentials = [set() for _ in range(len(self.cliques_max))]
        for idx, y in enumerate(self.cliques):
            ## to be assigned to junction tree cliques, if it is a subset of the junction tree clique
            for idx_, x in enumerate(self.cliques_max):
                if y.variables.issubset(x):
                    self.clique_max_potentials[idx_].add(idx)
            

    def get_z_value(self):
        """
        Compute the partition function (Z value) of the graphical model.
        
        What to do here:
        ----------------
        - Implement the message passing algorithm to compute the partition function (Z value).
        - The Z value is the normalization constant for the probability distribution.
        
        Refer to the problem statement for details on computing the partition function.
        """
        ## every maximal clique has a dictionary where key is a neighbour and value is the message (factor) received from that neighbour
        ## whereas message is like a factor potential over the variables of the maximal clique and the neighbour who sent the message
        self.clique_sum_messages = [{} for _ in range(len(self.cliques_max))]
        self.backward_msg_passing(0)
        self.forward_msg_passing(0)
        ## now we have the messages in the clique_sum_messages
        ## now we can compute the partition function
        z_value = 0
        vars_to_be_eliminated = self.cliques_max[0]
        for count in range(2**len(vars_to_be_eliminated)):
            assignment = dict(zip(sorted(list(vars_to_be_eliminated)), number_to_binary_vector(count, len(vars_to_be_eliminated))))
            prod = 1
            for neighbour in self.clique_max_adjacency_list[0]:
                prod *= self.clique_sum_messages[0][neighbour].get_value(assignment)
            for pot in self.clique_max_potentials[0]:
                prod *= self.cliques[pot].get_value(assignment)
            z_value += prod
        self.z_value = z_value
        return z_value
    

    def compute_marginals(self):
        """
        Compute the marginal probabilities for all variables in the graphical model.
        
        What to do here:
        ----------------
        - Use the message passing algorithm to compute the marginal probabilities for each variable.
        - Return the marginals as a list of lists, where each inner list contains the probabilities for a variable.
        
        Refer to the sample test case for the expected format of the marginals.
        """
        ## aassume that the junction tree is already created and the get_z_value function has been called, so we have the messages already
        marginals = [0 for _ in range(len(self.variables))]

        for idx, max_clique in enumerate(self.cliques_max):
            for var in max_clique:
                var_marginal0 = 0
                vars_to_be_eliminated = max_clique - {var}
                for count in range(2**len(vars_to_be_eliminated)):
                    assignment = dict(zip(sorted(list(vars_to_be_eliminated)), number_to_binary_vector(count, len(vars_to_be_eliminated))))
                    assignment[var] = 0
                    prod = 1
                    for neighbour in self.clique_max_adjacency_list[idx]:
                        # print(idx,neighbour)
                        # print(type(self.clique_sum_messages[idx]),type(neighbour))
                        # print(prod,self.clique_sum_messages[idx][neighbour].get_value(assignment))
                        prod *= self.clique_sum_messages[idx][neighbour].get_value(assignment)
                        
                    for pot in self.clique_max_potentials[idx]:
                        prod *= self.cliques[pot].get_value(assignment)
                    var_marginal0 += prod
                marginals[var] = [var_marginal0/self.z_value, 1-(var_marginal0/self.z_value)]
        return marginals

    def top_k_backward_msg_passing(self, clique, parent = -1, visited = set()):
        ### if parent is -1, a pseudo clique with no variables is considered and message is passed to that, in this case self.top_k_root is the pseudo clique
        ### here we do something smart, we store the top k assignments in the neighbour subtree in the junction tree for all assignment of the current clique in a heap
        ### now to construct a merged heap with top k assignments for the current clique, we need to merge the heaps of the neighbours, for this we make another heap that contains the heaps of neighbours and max is based on the top of the neighbor top k heaps
        visited.add(clique)
        for neighbour in self.clique_max_adjacency_list[clique]:
            if neighbour not in visited:
                self.top_k_backward_msg_passing(neighbour, clique, visited)
                vars_to_be_eliminated = self.cliques_max[clique].variables - self.cliques_max[neighbour].variables
                vars_to_be_preserved = self.cliques_max[clique].variables.intersection(self.cliques_max[neighbour].variables)
                self.top_k_messages[clique][neighbour] = []
                for count_preserve in range(self.clique_sum_messages[clique][neighbour].potentials):
                    # convert count_preserve to dictionary of assignments using zip
                    assignment_preserve = dict(zip(sorted(list(vars_to_be_preserved)), number_to_binary_vector(count_preserve, len(vars_to_be_preserved))))
                    heap = []
                    for count_eliminate in range(2**len(vars_to_be_eliminated)):
                        assignment_eliminate = dict(zip(sorted(list(vars_to_be_eliminated)), number_to_binary_vector(count_eliminate, len(vars_to_be_eliminated))))
                        assignment = {**assignment_preserve, **assignment_eliminate}
                        prod = 1
                        for neighbour_ in self.clique_max_adjacency_list[neighbour]:
                            if neighbour_ != clique:
                                prod *= self.clique_sum_messages[neighbour][neighbour_].get_value(assignment)
                        # the clique potentials now
                        for pot in self.clique_max_potentials[neighbour]:
                            prod *= self.cliques[pot].get_value(assignment)
                        heap.append((-prod, assignment))
                    heapq.heapify(heap)
                    self.top_k_messages[clique][neighbour].append(heap)
            else:
                assert neighbour == parent, "Error in junction tree"


    def compute_top_k(self):
        """
        Compute the top-k most probable assignments in the graphical model.
        
        What to do here:
        ----------------
        - Use the message passing algorithm to find the top-k assignments with the highest probabilities.
        - Return the assignments along with their probabilities in the specified format.
        
        Refer to the sample test case for the expected format of the top-k assignments.
        """
        # self.clique_max_potentials = [set() for _ in range(len(self.cliques_max))]
        # i have self.cliques_max .. list of cliques . ( each clique is a set of vertices .. eg .. set(3,5,10) )
        # i have self.clique_max_adjacency_list ....  self.clique_max_adjacency_list = [set() for _ in range(len(self.cliques_max))]
        # so i have maxx cliqes now .. 0 , 1 , 2 , .... (len(self.cliques_max)-1)
        # let 0th clique be the root ... # Let the 0th clique be the root.
        root = 0
        processed = set()  # Nodes whose messages are fully computed.
        stack = [(root, None)]  # Each element is a tuple: (current_node, parent)
        # message_dict stores messages for each edge (child, parent)
        # Each message is a dict mapping a key (a tuple for the separator assignment) 
        # to a list of top-k pairs (score, assignment)
        message_dict = {}

        counter_ = 0 # to maintain ... uniqneness wile cmparig

        # DFS postorder traversal of the junction tree.
        while stack:
            node, parent = stack[-1]

            children = [child for child in self.clique_max_adjacency_list[node] if child != parent]

            if any(child not in processed for child in children): # if any child not processed .. oush in stack .. and continue
                for child in children:
                    if child not in processed:
                        stack.append((child, node))
                        break
                continue

            # Process current node
            # Determine the separator between this node and its parent.
            if parent is not None:
                separator = sorted(list(self.cliques_max[node].intersection(self.cliques_max[parent])))
            else:
                separator = []  # At the root, no separator variables.
            # The full clique (node) variables sorted.
            clique_vars = sorted(list(self.cliques_max[node]))
            # The variables unique to this node (non-separator part).
            non_separator = sorted(list(set(clique_vars) - set(separator)))

            # For each assignment on the separator (if separator is empty, there is one assignment: {}).
            message_for_node = {}  # This will map separator assignments (as tuples) -> top-k list. ... aka heap
            for a in range(2 ** len(separator)):
                assign_sep = {var: bit for var, bit in zip(separator, number_to_binary_vector(a, len(separator)))}
                candidate_heap = []  # Heap will contain (score , assignment) pairs.
                # heap in python is bydefalut min-heap .. therefore parent_node_val <= child_node_val
                # as root .. is smallest val in heap .. directly pop() to maintain size k
                # Enumerate over all assignments of the non-separator variables.
                for b in range(2 ** len(non_separator)):
                    assign_non = {var: bit for var, bit in zip(non_separator, number_to_binary_vector(b, len(non_separator)))}
                    # get the full assignment for the clique
                    full_assignment = {}
                    full_assignment.update(assign_sep)
                    full_assignment.update(assign_non)
                    # Compute  local potential  ... phi1 * phi2 * phi3 ... 
                    local_score = 1
                    for cli_ in self.clique_max_potentials[node]: # set containing list of all original clique
                        local_score *= self.cliques[cli_].get_value(full_assignment)
                    # Now incorporate the messages from children (if any).
                    valid = True
                    children_msg_lists = []  # List to store each child's top-k list for this assignment.
                    for child in children:
                        # For each child, the separator is the intersection between node and child.
                        child_sep_vars = sorted(list(self.cliques_max[node].intersection(self.cliques_max[child])))
                        # Get the assignment for these variables from the current full_assignment.
                        key_child = tuple(full_assignment[var] for var in child_sep_vars)
                        # Look up the message from child to this node.
                        child_msg = message_dict.get((child, node), {}) # default emty set 
                        # If the child's message for this separator assignment is missing, skip this full assignment.
                        # ( note is this actaullay means thers a bug )
                        if key_child not in child_msg:
                            valid = False
                            break
                        children_msg_lists.append(child_msg[key_child])
                    if not valid:
                        continue

                    # Combine the children messages by taking the Cartesian product over their top-k lists.
                    # If there are no children, the product is simply 1.
                    if children_msg_lists: # take cartision product of top ks 
                        for combo in product(*children_msg_lists):
                            prod_score = 1
                            combined_child_assign = {}
                            for (score, count__  , child_assign) in combo:
                                prod_score *= score
                                combined_child_assign.update(child_assign)
                            total_score = local_score * prod_score
                            # The complete candidate assignment includes the node's full assignment plus children extensions.
                            combined_assignment = {}
                            combined_assignment.update(full_assignment)
                            combined_assignment.update(combined_child_assign) # incude seprator , non-sepratr , and prev all variable 
                            # Push this candidate into the heap
                            heapq.heappush(candidate_heap, (total_score, counter_ ,  combined_assignment))
                            counter_ += 1
                            if len(candidate_heap) > self.k:
                                heapq.heappop(candidate_heap)
                    else:
                        # If there are no children ( leaf nodes ) the candidate is just the full assignment with local_score.
                        heapq.heappush(candidate_heap, ( local_score, counter_ , full_assignment))
                        counter_ += 1
                        if len(candidate_heap) > self.k:
                            heapq.heappop(candidate_heap)
                # After processing all non-separator assignments, store the top-k list for this separator assignment.
                # Convert the heap into a sorted list (highest scores first).
                top_k_list = sorted([(score, cott ,  assign) for score, cott , assign in candidate_heap], key=lambda x: x[0] , reverse=True ) # sort acoording to scores reverse order
                # Use the separator assignment (as a tuple in the order of 'separator') as the key.
                key = tuple(assign_sep[var] for var in separator) # tuple is used for hashing .... as immutable 
                message_for_node[key] = top_k_list

            # Save the computed message for the edge (node, parent).
            message_dict[(node, parent)] = message_for_node
            processed.add(node)
            stack.pop()

        # After DFS the root message is stored with key (root, None).
        # At the root, the separator is empty (i.e. key = ()).
        final_message = message_dict[(root, None)]
        final_top_k = final_message.get((), [])
        return [(score / self.z_value , assign) for score, cott , assign in final_top_k]
        # done return this .. u have to retunn probablity , assignment
        # so devide at this point score value  .. aka self.z_value

        



########################################################################

# Do not change anything below this line

########################################################################

class Get_Input_and_Check_Output:
    def __init__(self, file_name):
        with open(file_name, 'r') as file:
            self.data = json.load(file)
    
    def get_output(self):
        n = len(self.data)
        output = []
        for i in range(1):
            inference = Inference(self.data[i]['Input'])
            inference.triangulate_and_get_cliques()
            inference.get_junction_tree()
            inference.assign_potentials_to_cliques()
            z_value = inference.get_z_value()
            marginals = inference.compute_marginals()
            # marginals = []
            # top_k_assignments = inference.compute_top_k()
            top_k_assignments = []
            output.append({
                'Marginals': marginals,
                'Top_k_assignments': top_k_assignments,
                'Z_value' : z_value
            })
            break
        self.output = output

    def write_output(self, file_name):
        with open(file_name, 'w') as file:
            json.dump(self.output, file, indent=4)


if __name__ == '__main__':
    evaluator = Get_Input_and_Check_Output('tc.json')
    evaluator.get_output()
    evaluator.write_output('Sample_Testcase_Output.json')