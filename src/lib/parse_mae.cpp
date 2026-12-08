/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

*/

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <boost/algorithm/string/predicate.hpp>

#include "Reader.hpp"
#include "Writer.hpp"
#include "MaeBlock.hpp"
#include "MaeConstants.hpp"

#include "parse_mae.h"
#include "parse_common.h"
#include "parse_error.h"
#include "atom_constants.h"

namespace mae = schrodinger::mae;

bool is_mae_filename(const std::string& filename) {
    return boost::algorithm::iends_with(filename, ".mae") ||
           boost::algorithm::iends_with(filename, ".maegz") ||
           boost::algorithm::iends_with(filename, ".mae.gz");
}

bool is_mae_content(const std::string& content) {
    // Maestro files start with a header block containing s_m_m2io_version or f_m_ct
    return content.find("s_m_m2io_version") != std::string::npos ||
           content.find("f_m_ct") != std::string::npos;
}

namespace {

struct mae_bond_info {
    sz u;
    sz v;
    int order;
    bool is_bridge;
    bool is_rotatable;
};

struct mae_mol_data {
    std::shared_ptr<mae::Block> block;
    std::vector<int> atomic_nums;
    std::vector<int> formal_charges;
    std::vector<fl> partial_charges;
    std::vector<vec> coords;
    std::vector<mae_bond_info> bonds;
    std::vector<std::vector<std::pair<sz, sz>>> adj; // neighbor idx, bond idx in bonds
    std::vector<parsed_atom> atoms;
};

bool is_non_ad_metal_atomic_num(int z) {
    switch (z) {
        case 11: // Na
        case 19: // K
        case 27: // Co
        case 28: // Ni
        case 29: // Cu
        case 48: // Cd
        case 80: // Hg
        case 92: // U
        case 3:  // Li
        case 4:  // Be
        case 13: // Al
        case 22: // Ti
        case 23: // V
        case 24: // Cr
        case 31: // Ga
        case 37: // Rb
        case 38: // Sr
        case 40: // Zr
        case 42: // Mo
        case 44: // Ru
        case 45: // Rh
        case 46: // Pd
        case 47: // Ag
        case 49: // In
        case 50: // Sn
        case 55: // Cs
        case 56: // Ba
        case 74: // W
        case 75: // Re
        case 76: // Os
        case 77: // Ir
        case 78: // Pt
        case 79: // Au
        case 82: // Pb
        case 83: // Bi
            return true;
        default:
            return false;
    }
}

void assign_mae_atom_type(sz idx, mae_mol_data& mol) {
    int z = mol.atomic_nums[idx];
    int fc = mol.formal_charges[idx];
    fl q = mol.partial_charges[idx];
    const vec& c = mol.coords[idx];
    sz ad = AD_TYPE_SIZE;
    bool non_ad_metal = false;

    const auto& neighbors = mol.adj[idx];

    switch (z) {
        case 1: { // H
            bool polar = false;
            if (!neighbors.empty()) {
                for (const auto& nb : neighbors) {
                    int nz = mol.atomic_nums[nb.first];
                    if (nz == 7 || nz == 8 || nz == 16) {
                        polar = true;
                        break;
                    }
                }
            } else {
                // Fallback if m_bond is absent: check distance to N, O, S
                for (sz j = 0; j < mol.atomic_nums.size(); ++j) {
                    if (j == idx) continue;
                    int nz = mol.atomic_nums[j];
                    if (nz == 7 || nz == 8 || nz == 16) {
                        if (vec_distance_sqr(c, mol.coords[j]) < 1.3 * 1.3) {
                            polar = true;
                            break;
                        }
                    }
                }
            }
            ad = polar ? AD_TYPE_HD : AD_TYPE_H;
            break;
        }
        case 6: // C
            ad = AD_TYPE_C;
            break;
        case 7: { // N
            if (fc > 0) {
                ad = AD_TYPE_N;
            } else {
                int order_sum = 0;
                bool is_amide = false;
                bool has_h = false;
                for (const auto& nb : neighbors) {
                    int bo = mol.bonds[nb.second].order;
                    order_sum += bo;
                    sz nidx = nb.first;
                    if (mol.atomic_nums[nidx] == 1) {
                        has_h = true;
                    } else if (mol.atomic_nums[nidx] == 6 && bo == 1) {
                        // Check if this carbon is double-bonded to O or S (amide)
                        for (const auto& cnb : mol.adj[nidx]) {
                            int cz = mol.atomic_nums[cnb.first];
                            int cbo = mol.bonds[cnb.second].order;
                            if ((cz == 8 || cz == 16) && cbo == 2) {
                                is_amide = true;
                                break;
                            }
                        }
                    }
                }
                if (order_sum > 3 || is_amide) {
                    ad = AD_TYPE_N;
                } else if (neighbors.size() == 3 && has_h && order_sum == 3) {
                    // Check if all heavy neighbors are sp2/aromatic (e.g. pyrrole NH)
                    // Default sp3 amine with H is NA, amide/quarternary is N
                    ad = AD_TYPE_NA;
                } else {
                    ad = AD_TYPE_NA;
                }
            }
            break;
        }
        case 8: // O
            ad = (fc > 0) ? AD_TYPE_O : AD_TYPE_OA;
            break;
        case 9: // F
            ad = AD_TYPE_F;
            break;
        case 12: // Mg
            ad = AD_TYPE_Mg;
            break;
        case 14: // Si
            ad = AD_TYPE_Si;
            break;
        case 15: // P
            ad = AD_TYPE_P;
            break;
        case 16: // S
            ad = (neighbors.size() <= 2 && fc <= 0) ? AD_TYPE_SA : AD_TYPE_S;
            break;
        case 17: // Cl
            ad = AD_TYPE_Cl;
            break;
        case 20: // Ca
            ad = AD_TYPE_Ca;
            break;
        case 25: // Mn
            ad = AD_TYPE_Mn;
            break;
        case 26: // Fe
            ad = AD_TYPE_Fe;
            break;
        case 30: // Zn
            ad = AD_TYPE_Zn;
            break;
        case 34: // Se (equivalent to S in atom_constants.h)
            ad = AD_TYPE_S;
            break;
        case 35: // Br
            ad = AD_TYPE_Br;
            break;
        case 53: // I
            ad = AD_TYPE_I;
            break;
        case 85: // At
            ad = AD_TYPE_At;
            break;
        default:
            if (is_non_ad_metal_atomic_num(z)) {
                non_ad_metal = true;
            } else {
                throw mae_parse_error("Unsupported atomic number " + std::to_string(z) + " in MAE file.");
            }
            break;
    }

    parsed_atom tmp(ad, q, c, static_cast<unsigned>(idx + 1));
    if (non_ad_metal) {
        tmp.xs = XS_TYPE_Met_D;
    }
    if (!tmp.acceptable_type()) {
        throw mae_parse_error("Could not assign valid AutoDock atom type for atomic number " + std::to_string(z));
    }
    mol.atoms.push_back(tmp);
}

mae_mol_data extract_mae_mol(const std::shared_ptr<mae::Block>& b) {
    if (!b->hasIndexedBlock(mae::ATOM_BLOCK)) {
        throw mae_parse_error("Missing m_atom block in f_m_ct.");
    }
    const auto atom_data = b->getIndexedBlock(mae::ATOM_BLOCK);
    const auto atomic_nums = atom_data->getIntProperty(mae::ATOM_ATOMIC_NUM);
    const auto xs = atom_data->getRealProperty(mae::ATOM_X_COORD);
    const auto ys = atom_data->getRealProperty(mae::ATOM_Y_COORD);
    const auto zs = atom_data->getRealProperty(mae::ATOM_Z_COORD);

    if (!atomic_nums || !xs || !ys || !zs) {
        throw mae_parse_error("m_atom block is missing required properties (i_m_atomic_number, r_m_x_coord, r_m_y_coord, r_m_z_coord).");
    }

    const sz n = atomic_nums->size();
    if (n == 0) {
        throw mae_parse_error("m_atom block contains 0 atoms.");
    }
    if (xs->size() != n || ys->size() != n || zs->size() != n) {
        throw mae_parse_error("Inconsistent array sizes in m_atom block.");
    }

    const auto partial_charges = atom_data->getRealProperty(mae::ATOM_PARTIAL_CHARGE);
    const auto formal_charges = atom_data->getIntProperty(mae::ATOM_FORMAL_CHARGE);

    mae_mol_data mol;
    mol.block = b;
    mol.atomic_nums.resize(n);
    mol.formal_charges.resize(n, 0);
    mol.partial_charges.resize(n, 0.0);
    mol.coords.resize(n);
    mol.adj.resize(n);

    for (sz i = 0; i < n; ++i) {
        mol.atomic_nums[i] = atomic_nums->at(i);
        mol.coords[i] = vec(xs->at(i), ys->at(i), zs->at(i));
        if (partial_charges && partial_charges->isDefined(i)) {
            mol.partial_charges[i] = static_cast<fl>(partial_charges->at(i));
        }
        if (formal_charges && formal_charges->isDefined(i)) {
            mol.formal_charges[i] = formal_charges->at(i);
        }
    }

    if (b->hasIndexedBlock(mae::BOND_BLOCK)) {
        const auto bond_data = b->getIndexedBlock(mae::BOND_BLOCK);
        const auto froms = bond_data->getIntProperty(mae::BOND_ATOM_1);
        const auto tos = bond_data->getIntProperty(mae::BOND_ATOM_2);
        const auto orders = bond_data->getIntProperty(mae::BOND_ORDER);

        if (froms && tos) {
            std::set<std::pair<sz, sz>> seen_edges;
            const sz nbonds = froms->size();
            for (sz k = 0; k < nbonds; ++k) {
                int u1 = froms->at(k);
                int v1 = tos->at(k);
                if (u1 < 1 || v1 < 1 || static_cast<sz>(u1) > n || static_cast<sz>(v1) > n) {
                    throw mae_parse_error("Bond atom index out of range in m_bond.");
                }
                sz u = static_cast<sz>(u1 - 1);
                sz v = static_cast<sz>(v1 - 1);
                if (u == v) continue;
                auto edge_key = std::make_pair(std::min(u, v), std::max(u, v));
                if (seen_edges.count(edge_key)) continue;
                seen_edges.insert(edge_key);

                int order = (orders && orders->isDefined(k)) ? orders->at(k) : 1;
                sz bidx = mol.bonds.size();
                mol.bonds.push_back({u, v, order, false, false});
                mol.adj[u].push_back({v, bidx});
                mol.adj[v].push_back({u, bidx});
            }
        }
    }

    mol.atoms.reserve(n);
    for (sz i = 0; i < n; ++i) {
        assign_mae_atom_type(i, mol);
    }

    return mol;
}

// Tarjan's bridge-finding algorithm to identify bonds not in any cycle
void find_bridges_dfs(sz u, sz parent_bond, int& timer,
                      std::vector<int>& tin, std::vector<int>& low,
                      std::vector<bool>& visited, mae_mol_data& mol) {
    visited[u] = true;
    tin[u] = low[u] = timer++;
    for (const auto& nb : mol.adj[u]) {
        sz v = nb.first;
        sz bidx = nb.second;
        if (bidx == parent_bond) continue;
        if (visited[v]) {
            low[u] = std::min(low[u], tin[v]);
        } else {
            find_bridges_dfs(v, bidx, timer, tin, low, visited, mol);
            low[u] = std::min(low[u], low[v]);
            if (low[v] > tin[u]) {
                mol.bonds[bidx].is_bridge = true;
            }
        }
    }
}

bool is_amide_cn_bond(sz u, sz v, const mae_mol_data& mol) {
    auto check_pair = [&](sz c_idx, sz n_idx) {
        if (mol.atomic_nums[c_idx] != 6 || mol.atomic_nums[n_idx] != 7) return false;
        for (const auto& nb : mol.adj[c_idx]) {
            int nz = mol.atomic_nums[nb.first];
            int bo = mol.bonds[nb.second].order;
            if ((nz == 8 || nz == 16) && bo == 2) {
                return true;
            }
        }
        return false;
    };
    return check_pair(u, v) || check_pair(v, u);
}

void identify_rotatable_bonds(mae_mol_data& mol) {
    const sz n = mol.atoms.size();
    std::vector<int> tin(n, -1), low(n, -1);
    std::vector<bool> visited(n, false);
    int timer = 0;
    for (sz i = 0; i < n; ++i) {
        if (!visited[i]) {
            find_bridges_dfs(i, max_sz, timer, tin, low, visited, mol);
        }
    }

    std::vector<sz> heavy_deg(n, 0);
    for (sz i = 0; i < n; ++i) {
        for (const auto& nb : mol.adj[i]) {
            if (mol.atomic_nums[nb.first] != 1) {
                heavy_deg[i]++;
            }
        }
    }

    for (auto& b : mol.bonds) {
        if (b.order == 1 && b.is_bridge &&
            heavy_deg[b.u] >= 2 && heavy_deg[b.v] >= 2 &&
            !is_amide_cn_bond(b.u, b.v, mol)) {
            b.is_rotatable = true;
        }
    }
}

void build_parsing_struct_dfs(sz frag_idx, sz parent_frag,
                              const std::vector<std::vector<sz>>& frags,
                              const std::vector<std::vector<std::tuple<sz, sz, sz>>>& frag_adj, // neighbor_frag, atom_in_this, atom_in_child
                              const mae_mol_data& mol,
                              parsing_struct& ps) {
    // Map atom index -> index within ps.atoms
    std::map<sz, sz> atom_to_ps_idx;
    for (sz a : frags[frag_idx]) {
        atom_to_ps_idx[a] = ps.atoms.size();
        ps.add_with_index(mol.atoms[a], a);
    }

    for (const auto& edge : frag_adj[frag_idx]) {
        sz child_frag = std::get<0>(edge);
        sz u_atom = std::get<1>(edge);
        sz v_atom = std::get<2>(edge);
        if (child_frag == parent_frag) continue;

        parsing_struct child_ps;
        build_parsing_struct_dfs(child_frag, frag_idx, frags, frag_adj, mol, child_ps);

        // Find v_atom's index in child_ps.atoms and mark it immobile_atom
        bool found_immobile = false;
        for (sz k = 0; k < frags[child_frag].size(); ++k) {
            if (frags[child_frag][k] == v_atom) {
                child_ps.immobile_atom = k;
                found_immobile = true;
                break;
            }
        }
        VINA_CHECK(found_immobile);

        sz u_ps_idx = atom_to_ps_idx[u_atom];
        ps.atoms[u_ps_idx].ps.push_back(std::move(child_ps));
    }
}

model build_ligand_model_from_mae(mae_mol_data& mol, atom_type::t atype) {
    identify_rotatable_bonds(mol);

    const sz n = mol.atoms.size();
    std::vector<sz> frag_id(n, max_sz);
    std::vector<std::vector<sz>> frags;

    // Connected components ignoring rotatable bonds
    for (sz i = 0; i < n; ++i) {
        if (frag_id[i] != max_sz) continue;
        sz fid = frags.size();
        frags.emplace_back();
        std::queue<sz> q;
        q.push(i);
        frag_id[i] = fid;
        while (!q.empty()) {
            sz u = q.front();
            q.pop();
            frags[fid].push_back(u);
            for (const auto& nb : mol.adj[u]) {
                if (mol.bonds[nb.second].is_rotatable) continue;
                sz v = nb.first;
                if (frag_id[v] == max_sz) {
                    frag_id[v] = fid;
                    q.push(v);
                }
            }
        }
    }

    const sz nfrags = frags.size();
    std::vector<std::vector<std::tuple<sz, sz, sz>>> frag_adj(nfrags);
    sz torsdof = 0;
    for (const auto& b : mol.bonds) {
        if (!b.is_rotatable) continue;
        sz fu = frag_id[b.u];
        sz fv = frag_id[b.v];
        VINA_CHECK(fu != fv);
        frag_adj[fu].emplace_back(fv, b.u, b.v);
        frag_adj[fv].emplace_back(fu, b.v, b.u);
        torsdof++;
    }

    // Find connected components of fragments (usually 1 unless disconnected molecules)
    // Choose root fragment in the largest connected component minimizing tree eccentricity
    std::vector<sz> frag_comp(nfrags, max_sz);
    std::vector<std::vector<sz>> comp_frags;
    std::vector<sz> comp_atom_count;
    for (sz f = 0; f < nfrags; ++f) {
        if (frag_comp[f] != max_sz) continue;
        sz cid = comp_frags.size();
        comp_frags.emplace_back();
        sz atoms_cnt = 0;
        std::queue<sz> q;
        q.push(f);
        frag_comp[f] = cid;
        while (!q.empty()) {
            sz cur = q.front();
            q.pop();
            comp_frags[cid].push_back(cur);
            atoms_cnt += frags[cur].size();
            for (const auto& e : frag_adj[cur]) {
                sz nxt = std::get<0>(e);
                if (frag_comp[nxt] == max_sz) {
                    frag_comp[nxt] = cid;
                    q.push(nxt);
                }
            }
        }
        comp_atom_count.push_back(atoms_cnt);
    }

    sz main_comp = 0;
    for (sz c = 1; c < comp_atom_count.size(); ++c) {
        if (comp_atom_count[c] > comp_atom_count[main_comp]) {
            main_comp = c;
        }
    }

    // Pick root fragment in main_comp minimizing max depth, tie-break by largest fragment
    sz root_frag = comp_frags[main_comp][0];
    sz best_ecc = max_sz;
    sz best_size = 0;
    for (sz f : comp_frags[main_comp]) {
        std::vector<sz> dist(nfrags, max_sz);
        std::queue<sz> q;
        q.push(f);
        dist[f] = 0;
        sz max_d = 0;
        while (!q.empty()) {
            sz cur = q.front();
            q.pop();
            max_d = std::max(max_d, dist[cur]);
            for (const auto& e : frag_adj[cur]) {
                sz nxt = std::get<0>(e);
                if (dist[nxt] == max_sz) {
                    dist[nxt] = dist[cur] + 1;
                    q.push(nxt);
                }
            }
        }
        if (max_d < best_ecc || (max_d == best_ecc && frags[f].size() > best_size)) {
            best_ecc = max_d;
            best_size = frags[f].size();
            root_frag = f;
        }
    }

    non_rigid_parsed nrp;
    context c(n, parsed_line("", boost::optional<sz>()));
    parsing_struct p;
    build_parsing_struct_dfs(root_frag, max_sz, frags, frag_adj, mol, p);

    // If there are disconnected counterions/fragments, attach their atoms rigidly to root
    for (sz cid = 0; cid < comp_frags.size(); ++cid) {
        if (cid == main_comp) continue;
        for (sz f : comp_frags[cid]) {
            for (sz a : frags[f]) {
                p.add_with_index(mol.atoms[a], a);
            }
        }
    }

    postprocess_ligand(nrp, p, c, static_cast<unsigned>(torsdof));
    VINA_CHECK(nrp.atoms_atoms_bonds.dim() == nrp.atoms.size());

    model_initializer tmp(atype);
    tmp.initialize_from_nrp(nrp, c, true);
    tmp.initialize(nrp.mobility_matrix());
    tmp.m.set_ligand_mae_block(0, mol.block);
    return tmp.m;
}

} // namespace

model parse_receptor_mae(const std::string& rigid_name, const std::string& flex_name, atom_type::t atype) {
    rigid r;
    model_initializer tmp(atype);

    if (!rigid_name.empty()) {
        std::shared_ptr<mae::Block> b;
        try {
            mae::Reader reader(rigid_name);
            b = reader.next(mae::CT_BLOCK);
            if (!b) {
                throw mae_parse_error("No f_m_ct structure block found in receptor file: " + rigid_name);
            }
        } catch (const mae_parse_error&) {
            throw;
        } catch (const std::exception& e) {
            throw mae_parse_error(std::string("Failed to read receptor MAE file \"") + rigid_name + "\": " + e.what());
        }

        mae_mol_data mol = extract_mae_mol(b);
        r.atoms.reserve(mol.atoms.size());
        for (const auto& pa : mol.atoms) {
            r.atoms.push_back(static_cast<atom>(pa));
        }
        tmp.initialize_from_rigid(r);
    }

    if (!flex_name.empty()) {
        throw mae_parse_error("Flexible side chains (--flex) in MAE format are not supported.");
    }

    distance_type_matrix mobility_matrix;
    tmp.initialize(mobility_matrix);
    return tmp.m;
}

model parse_ligand_mae_from_file(const std::string& name, atom_type::t atype) {
    std::shared_ptr<mae::Block> b;
    try {
        mae::Reader reader(name);
        b = reader.next(mae::CT_BLOCK);
        if (!b) {
            throw mae_parse_error("No f_m_ct structure block found in ligand file: " + name);
        }
    } catch (const mae_parse_error&) {
        throw;
    } catch (const std::exception& e) {
        throw mae_parse_error(std::string("Failed to read ligand MAE file \"") + name + "\": " + e.what());
    }

    mae_mol_data mol = extract_mae_mol(b);
    return build_ligand_model_from_mae(mol, atype);
}

model parse_ligand_mae_from_string(const std::string& content, atom_type::t atype) {
    std::shared_ptr<mae::Block> b;
    try {
        auto stream = std::make_shared<std::istringstream>(content);
        mae::Reader reader(stream);
        b = reader.next(mae::CT_BLOCK);
        if (!b) {
            throw mae_parse_error("No f_m_ct structure block found in ligand MAE string.");
        }
    } catch (const mae_parse_error&) {
        throw;
    } catch (const std::exception& e) {
        throw mae_parse_error(std::string("Failed to parse ligand MAE string: ") + e.what());
    }

    mae_mol_data mol = extract_mae_mol(b);
    return build_ligand_model_from_mae(mol, atype);
}

void update_mae_ligand_pose(const model& m, sz ligand_idx,
                            double energy, double lb, double ub,
                            double inter, double intra, double unbound) {
    ligand lig = m.get_ligand(ligand_idx);
    if (!lig.mae_block) return;

    auto atom_data = lig.mae_block->getIndexedBlock(mae::ATOM_BLOCK);
    if (!atom_data) return;

    auto xs = atom_data->getRealProperty(mae::ATOM_X_COORD);
    auto ys = atom_data->getRealProperty(mae::ATOM_Y_COORD);
    auto zs = atom_data->getRealProperty(mae::ATOM_Z_COORD);
    if (!xs || !ys || !zs) return;

    const sz n = lig.cont.size();
    for (sz i = 0; i < n; ++i) {
        if (lig.cont[i].second) {
            const vec& c = m.get_coords(lig.cont[i].second.get());
            xs->set(i, c[0]);
            ys->set(i, c[1]);
            zs->set(i, c[2]);
        }
    }

    lig.mae_block->setRealProperty("r_vina_score", energy);
    lig.mae_block->setRealProperty("r_vina_rmsd_lb", lb);
    lig.mae_block->setRealProperty("r_vina_rmsd_ub", ub);
    lig.mae_block->setRealProperty("r_vina_inter", inter);
    lig.mae_block->setRealProperty("r_vina_intra", intra);
    lig.mae_block->setRealProperty("r_vina_unbound", unbound);
}

MaePoseWriter::MaePoseWriter(const std::string& filename)
    : m_writer(new mae::Writer(filename)) {}

MaePoseWriter::MaePoseWriter()
    : m_oss(std::make_shared<std::ostringstream>()),
      m_writer(new mae::Writer(m_oss)) {}

MaePoseWriter::~MaePoseWriter() = default;

void MaePoseWriter::write_ligand(const model& m, sz ligand_idx,
                                 double energy, double lb, double ub,
                                 double inter, double intra, double unbound) {
    update_mae_ligand_pose(m, ligand_idx, energy, lb, ub, inter, intra, unbound);
    ligand lig = m.get_ligand(ligand_idx);
    if (lig.mae_block) {
        m_writer->write(lig.mae_block);
    }
}

std::string MaePoseWriter::str() const {
    return m_oss ? m_oss->str() : std::string();
}
