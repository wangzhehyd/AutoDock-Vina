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

#ifndef VINA_PARSE_MAE_H
#define VINA_PARSE_MAE_H

#include <string>
#include <vector>
#include "model.h"

bool is_mae_filename(const std::string& filename);
bool is_mae_content(const std::string& content);

model parse_receptor_mae(const std::string& rigid_name = std::string(),
                         const std::string& flex_name = std::string(),
                         atom_type::t atype = atom_type::XS);
model parse_ligand_mae_from_file(const std::string& name, atom_type::t atype);
model parse_ligand_mae_from_string(const std::string& content, atom_type::t atype);

void update_mae_ligand_pose(const model& m, sz ligand_idx,
                            double energy, double lb, double ub,
                            double inter, double intra, double unbound);

class MaePoseWriter {
public:
    explicit MaePoseWriter(const std::string& filename);
    MaePoseWriter();
    ~MaePoseWriter();
    void write_ligand(const model& m, sz ligand_idx,
                      double energy, double lb, double ub,
                      double inter, double intra, double unbound);
    std::string str() const;
private:
    std::shared_ptr<std::ostringstream> m_oss;
    std::unique_ptr<schrodinger::mae::Writer> m_writer;
};

#endif
