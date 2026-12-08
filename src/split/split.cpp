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

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
           The Olson Lab, 
           The Scripps Research Institute

*/

#include <iostream>
#include <string>
#include <exception>
#include <vector> // ligand paths
#include <list>
#include <fstream> //  getline?
#include <cmath> // for ceila
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>

#include "file.h"
#include "parse_error.h"
#include "Reader.hpp"
#include "Writer.hpp"
#include "MaeConstants.hpp"
#include "MaeBlock.hpp"

path make_path(const std::string& str) {
    boost::filesystem::path p(str);
	return p;
}

std::string default_prefix(const std::string& input_name, const std::string& add) {
	std::string tmp = input_name;
	if(tmp.size() >= 7 && tmp.substr(tmp.size()-7, 7) == ".mae.gz")
		tmp.resize(tmp.size() - 7);
	else if(tmp.size() >= 6 && tmp.substr(tmp.size()-6, 6) == ".maegz")
		tmp.resize(tmp.size() - 6);
	else if(tmp.size() >= 4 && tmp.substr(tmp.size()-4, 4) == ".mae")
		tmp.resize(tmp.size() - 4);
	return tmp + add;
}

struct usage_error : public std::runtime_error {
	usage_error(const std::string& message) : std::runtime_error(message) {}
};

typedef std::vector<std::shared_ptr<schrodinger::mae::Block>> mae_blocks;

mae_blocks parse_multimodel_mae(const std::string& input) {
	mae_blocks tmp;
	try {
		schrodinger::mae::Reader reader(input);
		std::shared_ptr<schrodinger::mae::Block> b;
		while((b = reader.next(schrodinger::mae::CT_BLOCK)) != nullptr) {
			tmp.push_back(b);
		}
	} catch(const std::exception& e) {
		throw mae_parse_error(std::string("Failed to read MAE file \"") + input + "\": " + e.what());
	}
	return tmp;
}

void write_multimodel_mae(const mae_blocks& blocks, const std::string& ligand_prefix) {
	sz how_many = blocks.size();
	std::streamsize w = static_cast<std::streamsize>(to_string(how_many).size());
	sz counter = 0;
	for(const auto& b : blocks) {
		++counter;
		const std::string add = to_string(counter, w, '0') + ".mae";
		schrodinger::mae::Writer writer(ligand_prefix + add);
		writer.write(b);
	}
}

int main(int argc, char* argv[]) {
	using namespace boost::program_options;
	const bool advanced = false;
	const std::string git_version = VERSION;
	const std::string version_string = "AutoDock Vina MAE Split " + git_version;

	const std::string error_message = "\n\n\
Please contact the author, Dr. Oleg Trott <ot14@columbia.edu>, so\n\
that this problem can be resolved. The reproducibility of the\n\
error may be vital, so please remember to include the following in\n\
your problem report:\n\
* the EXACT error message,\n\
* your version of the program,\n\
* the computer system you are running it on,\n\
* command line and configuration file options,\n\
* input (if possible),\n\
\n\
Thank you!\n";

	try {
		std::string input_name, ligand_prefix = "ligand_", flex_prefix = "flex_";
		bool help = false, version = false;
		options_description inputs("Input");
		inputs.add_options()
			("input", value<std::string>(&input_name), "input to split (MAE)")
		;
		options_description outputs("Output (optional) - defaults are chosen based on the input file name");
		outputs.add_options()
			("ligand", value<std::string>(&ligand_prefix), "prefix for ligands")
			("flex", value<std::string>(&flex_prefix), "prefix for side chains")
		;
		options_description info("Information (optional)");
		info.add_options()
			("help", bool_switch(&help), "print this message")
			("version", bool_switch(&version), "print program version")
		;
		options_description desc;
		desc.add(inputs).add(outputs).add(info);

		std::cout << version_string << '\n';
		positional_options_description positional; // remains empty
		variables_map vm;
		try {
			store(command_line_parser(argc, argv)
				.options(desc)
				.style(command_line_style::default_style ^ command_line_style::allow_guessing)
				.positional(positional)
				.run(), 
				vm);
			notify(vm); 
		}
		catch(boost::program_options::error& e) {
			std::cerr << "Command line parse error: " << e.what() << '\n' << "\nCorrect usage:\n" << desc << '\n';
			return 1;
		}
		if(help) {
			std::cout << desc << '\n';
			return 0;
		}
		if(version) {
			return 0;
		}

		if(vm.count("input") <= 0) {
			std::cerr << "Missing input.\n" << "\nCorrect usage:\n" << desc << '\n';
			return 1;
		}
		if(vm.count("ligand") <= 0) {
			ligand_prefix = default_prefix(input_name, "_ligand_");
			std::cout << "Prefix for ligands will be " << ligand_prefix << '\n';
		}
		if(vm.count("flex") <= 0) {
			flex_prefix = default_prefix(input_name, "_flex_");
			std::cout << "Prefix for flexible side chains will be " << flex_prefix << '\n';
		}
		const mae_blocks tmp = parse_multimodel_mae(input_name);
		write_multimodel_mae(tmp, ligand_prefix);
	}
	catch(file_error& e) {
		std::cerr << "\n\nError: could not open \"" << e.name.string() << "\" for " << (e.in ? "reading" : "writing") << ".\n";
		return 1;
	}
	catch(boost::filesystem::filesystem_error& e) {
		std::cerr << "\n\nFile system error: " << e.what() << '\n';
		return 1;
	}
	catch(usage_error& e) {
		std::cerr << "\n\nUsage error: " << e.what() << ".\n";
		return 1;
	}
	catch(mae_parse_error& e) {
		std::cerr << e.what();
        return 1;
	}
	catch(std::bad_alloc&) {
		std::cerr << "\n\nError: insufficient memory!\n";
		return 1;
	}

	// Errors that shouldn't happen:

	catch(std::exception& e) { 
		std::cerr << "\n\nAn error occurred: " << e.what() << ". " << error_message;
		return 1; 
	}
	catch(internal_error& e) {
		std::cerr << "\n\nAn internal error occurred in " << e.file << "(" << e.line << "). " << error_message;
		return 1;
	}
	catch(...) {
		std::cerr << "\n\nAn unknown error occurred. " << error_message;
		return 1;
	}
}
