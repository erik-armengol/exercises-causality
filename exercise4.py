from collections import defaultdict

class Prob:
    def __init__(self, dep=None, cond=None):
        # dep and cond are sets of letters (or words) representing the dependent and
        # conditioning random variables respectively. Only rule: Dont start with "/"
        self.dep = set(dep) if dep is not None else set()
        self.cond = set(cond) if cond is not None and dep is not None and dep!=set() else set()
        self.all = self.dep|self.cond
        
    def length(self, opt=3):
        if opt==1:
            l = len(self.dep)
        elif opt==2:
            l = len(self.cond)
        elif opt==3:
            l = len(self.all)
        return l
    
    def __len__(self):
        return len(self.all)
        
    def __lt__(self, other):
        return len(self) < len(other)
    
    def __eq__(self, other):
        if not isinstance(other, Prob):
            return NotImplemented
        return self.dep == other.dep and self.cond == other.cond
    
    def __str__(self):
        str_dep = ','.join(map(str, sorted(self.dep)))
        str_cond = ','.join(map(str, sorted(self.cond)))
        str_all = f"P({str_dep}|{str_cond})" if len(self.cond)!=0 else f"P({str_dep})"
        return str_all if len(self.dep)!=0 else "1"

    def __repr__(self):
        return str(self)
    
    
class NumerDenom:
    def __init__(self, expr: list=None, expr_idx: list=None):
        self.expr = expr.copy() if expr is not None else [Prob()]
        
        if expr_idx is None:
            self.extract_idx()
        else:
            self.expr_idx = expr_idx
        
        self.move_idx()
        self.inv_prod_rule()
        self.check_ones()
        
        
    def inv_prod_rule(self):
        simplification_made = True
        while simplification_made:
            simplification_made = False
            
            total_len_pos = NumerDenom.get_idx_by_len(self.expr, 3)
            cond_len_pos = NumerDenom.get_idx_by_len(self.expr, 2)
            
            common_lens = list(total_len_pos.keys() & cond_len_pos.keys() - {0})
            n_lens = len(common_lens)
            
            k = 0
            while k < n_lens:
                pos1 = total_len_pos.get(common_lens[k])
                pos2 = cond_len_pos.get(common_lens[k])
                
                for id1 in pos1.copy():
                    p1 = self.expr[id1]
                    
                    j = 0
                    while j < len(pos2):
                        id2 = pos2[j]
                        p2 = self.expr[id2]
                        
                        if p1.all == p2.cond:        # Inverse product rule
                            self.expr[id1] = Prob()
                            self.expr[id2] = Prob(p1.dep|p2.dep, p1.cond)
                            simplification_made = True
                            
                            total_len_pos[common_lens[k]].remove(id1)
                            total_len_pos[0].append(id1)
                            
                            cond_len_pos[p1.length(2)].remove(id1)
                            cond_len_pos[0].append(id1)
                            
                            cond_len_pos[p2.length(2)].remove(id2)
                            cond_len_pos[p1.length(2)].append(id2)
                            
                            break
                        
                        else:
                            j += 1
                k += 1
        
    @staticmethod
    def get_idx_by_len(list_probs, opt=3):
        pos_by_len = defaultdict(list)
        for i, x in enumerate(list_probs):
            pos_by_len[x.length(opt)].append(i)
        return pos_by_len
        

    def extract_idx(self):
        i = 0
        self.expr_idx = set()
        while i < len(self.expr):
            if isinstance(self.expr[i], str):
                self.expr_idx.add(self.expr[i])
                self.expr.pop(i)
            else:
                i += 1
    

    def move_idx(self):
        # lst_idx will be the dictionary with the sum indices (sin or sid)
        # lst_nd will be the related list (numer or denom)
        # This function moves the sum indices. The start to the right and the end to the left.
        # If they meet, then it simplifies, if not, it gets stuck and goes to the next.
        
        simplification_made = True
        while simplification_made:
            simplification_made = False
            
            dic = dict.fromkeys(self.expr_idx, 0) | dict.fromkeys(["/" + w for w in self.expr_idx], len(self.expr)-1)
            for x, i in dic.items():
                if i != -1:
                    var = x.lstrip("/")
                    next_x = False
                    while not next_x:
                        if dic[var] > dic[NumerDenom.toggle(var)]:
                            raise Exception("Error: There should not be an index sum without his variable anywhere.")
                        
                        elif dic[var] == dic[NumerDenom.toggle(var)]:
                            if var in self.expr[i].dep:
                                p = Prob(self.expr[i].dep - {var}, self.expr[i].cond)
                                # if len(p)!=0:
                                self.expr[i] = p
                                # else:
                                #     self.expr[i] = Prob()
                                simplification_made = True
                                
                                dic[var], dic[NumerDenom.toggle(var)] = -1, -1
                                self.expr_idx.discard(var)
                                next_x = True
                                
                            else:
                                raise Exception("Error: There should not be an index sum without a dependent variable anywhere.")
                        
                        else:
                            if var in self.expr[i].all:
                                dic[x] = i
                                next_x = True
                            else:
                                i += NumerDenom.sign(x)
                                dic[x] = i
    
    def check_ones(self):
        for i in sorted(NumerDenom.get_idx_by_len(self.expr)[0], reverse=True):
            self.expr.pop(i)
    
    @staticmethod
    def toggle(x):
        return x.lstrip("/") if x.startswith("/") else "/"+x
    
    @staticmethod
    def sign(x):
        return -1 if x.startswith("/") else 1
    
    def __str__(self):
        sum_str = f"sum[{','.join(map(str, sorted(self.expr_idx)))}]" if len(self.expr_idx)!=0 else ""
        return  sum_str + ''.join(map(str, sorted(self.expr)))

    def __repr__(self):
        return str(self)
    

class Expr:
    # numer = numerator, denom = denominator
    # They should be a list of:
    #   strings: A string of a random variable. Represents a sum of indices of that variable.
    #   Prob objects
    #   Expr objects
    # Nested lists as input are allowed.
    # Use primes "X'" or other differences for different sums of the same random variable
    # This also applies to the denominator. If it is summed, modify the name.
    # The calculations will be made as if these objects were multiplying each other
    
    def __init__(self, numer: list=None, denom: list=None):
        
        numer = numer.copy() if numer is not None else [Prob()]
        denom = denom.copy() if denom is not None else [Prob()]
        self.numer = []
        self.denom = []
        self.sum_idx_numer = None
        self.sum_idx_denom = None
    
        self.unravel(numer.copy(), denom)
        self.simplify_expressions()
        self.prod_rule()
        self.simplify_expressions()
        
        
    def unravel(self, numer=None, denom=None):
        if numer is not None:
            for x in numer:
                if isinstance(x, Expr):
                    self.numer.extend(x.numer)
                    self.denom.extend(x.denom)
                elif isinstance(x, list):
                    self.unravel(x)
                elif isinstance(x, Prob) or isinstance(x, str):
                    self.numer.append(x)
                else:
                    raise Exception("Error: Only list, Expr and Prob and str can be in the input.")
        
        if denom is not None:
            for x in denom:
                if isinstance(x, Expr):
                    self.numer.extend(x.denom)
                    self.denom.extend(x.numer)
                elif isinstance(x, list):
                    self.unravel(None, x)
                elif isinstance(x, Prob) or isinstance(x, str):
                    self.denom.append(x)
                else:
                    raise Exception("Error: Only list, Expr and Prob and str can be in the input.")
                
        
    def simplify_expressions(self):
        simple_numer = NumerDenom(self.numer, self.sum_idx_numer)
        simple_denom = NumerDenom(self.denom, self.sum_idx_denom)
        self.numer = simple_numer.expr
        self.denom = simple_denom.expr
        self.sum_idx_numer = simple_numer.expr_idx
        self.sum_idx_denom = simple_denom.expr_idx
    
    def prod_rule(self):
        
        simplification_made = True
        while simplification_made:
            simplification_made = False
            
            cond_len_pos_numer = NumerDenom.get_idx_by_len(self.numer, 2)
            cond_len_pos_denom = NumerDenom.get_idx_by_len(self.denom, 2)
            
            common_lens = list(cond_len_pos_numer.keys() & cond_len_pos_denom.keys())
            n_lens = len(common_lens)
                
            k = 0
            while k < n_lens:
                pos1 = cond_len_pos_numer.get(common_lens[k])
                pos2 = cond_len_pos_denom.get(common_lens[k])
                
                for id1 in pos1.copy():
                    p1 = self.numer[id1]
                    
                    if p1 != Prob():
                    
                        j = 0
                        while j < len(pos2):
                            id2 = pos2[j]
                            p2 = self.denom[id2]
                            
                            if p2 != Prob():
                            
                                if p1.cond == p2.cond and p1.dep & p2.dep:                         # if equal conds and common deps, look at deps
                                    if p1.dep == p2.dep:                                           # if equal, then same expression => 1 (Prob() = 1)
                                        self.numer[id1] = Prob()
                                        self.denom[id2] = Prob()
                                        
                                    elif p1.dep - p2.dep:                                          # if more elements in p1 then reduction
                                        self.numer[id1] = Prob(p1.dep-p2.dep, p2.dep|p1.cond)
                                        self.denom[id2] = Prob()
                                        
                                    else:                                                          # if more elements in p2 then reduction but in the denominator
                                        self.numer[id1] = Prob()
                                        self.denom[id2] = Prob(p2.dep-p1.dep, p1.dep|p2.cond)
                                        
                                    simplification_made = True
                                
                            j += 1
                k += 1
    
    
    def __str__(self):
        sum_str_numer = f"sum[{','.join(map(str, sorted(self.sum_idx_numer)))}]" if len(self.sum_idx_numer)!=0 else ""
        sum_str_denom = f"/sum[{','.join(map(str, sorted(self.sum_idx_denom)))}]" if len(self.sum_idx_denom)!=0 else ""
        str_numer = ''.join(map(str, sorted(self.numer)))
        str_denom = "(" + ''.join(map(str, sorted(self.denom))) + ")" if sum([len(p) for p in self.denom]) != 0 else ""
        str_all = sum_str_numer + str_numer + sum_str_denom + str_denom
        return str_all

    def __repr__(self):
        return str(self)