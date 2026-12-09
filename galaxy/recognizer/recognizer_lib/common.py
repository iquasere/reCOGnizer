"""
Shared command, FASTA and dataframe helpers.
"""

from argparse import ArgumentTypeError
from subprocess import PIPE
from subprocess import Popen
from subprocess import check_output
from subprocess import run
from time import gmtime
from time import strftime
import numpy as np
import pandas as pd
import shlex

__version__ = '1.13.0'
print_commands = False


def timed_message(message):
    print(f'{strftime("%Y-%m-%d %H:%M:%S", gmtime())}: {message}')


def run_command(bash_command, print_command=None, stdout=None, stderr=None):
    if print_command is None:
        print_command = print_commands
    if print_command:
        print(f'{bash_command}\n')
    run(shlex.split(bash_command), stdout=stdout, stderr=stderr, check=True)


def human_time(seconds):
    days = seconds // 86400
    if days > 0:
        return strftime(f"{days}d%Hh%Mm%Ss", gmtime(seconds))
    return strftime("%Hh%Mm%Ss", gmtime(seconds))


def run_pipe_command(bash_command, file='', mode='w', print_command=None, report_runtime=True):
    if print_command is None:
        print_command = print_commands
    if print_command:
        print(f'{bash_command}{f" > {file}" if file != "" else ""}')
    if file == '':
        process = Popen(bash_command, stdin=PIPE, shell=True)
        process.communicate()
        if process.returncode != 0:
            raise RuntimeError(f"Command '{bash_command}' failed with exit code {process.returncode}")
    elif file == 'PIPE':
        process = Popen(bash_command, stdin=PIPE, shell=True, stdout=PIPE)
        output = process.communicate()[0].decode('utf8')
        if process.returncode != 0:
            raise RuntimeError(f"Command '{bash_command}' failed with exit code {process.returncode}")
        return output
    else:
        with open(file, mode) as output_file:
            process = Popen(bash_command, stdin=PIPE, shell=True, stdout=output_file)
            process.communicate()
            if process.returncode != 0:
                raise RuntimeError(f"Command '{bash_command}' failed with exit code {process.returncode}")


def str2bool(v):
    if v.lower() == 'auto':
        return 'auto'
    elif v.lower() in ('yes', 'true', 't', 'y', '1'):
        return True
    elif v.lower() in ('no', 'false', 'f', 'n', '0'):
        return False
    else:
        raise ArgumentTypeError('Boolean value expected.')


def expand_by_list_column(df, column='Functional category (letter)'):
    lens = [len(item) for item in df[column]]
    dictionary = {}
    for col in df.columns:
        dictionary[col] = np.repeat(df[col].values, lens)
    dictionary[column] = np.concatenate(df[column].values)
    return pd.DataFrame(dictionary)


def split(a, n):
    k, m = divmod(len(a), n)
    return (a[i * k + min(i, m):(i + 1) * k + min(i + 1, m)] for i in range(n))


def count_on_file(expression, file, compressed=False):
    return int(check_output(f"{'zgrep' if compressed else 'grep'} -c '{expression}' {file}", shell=True))


def parse_fasta_on_memory(file):
    lines = [line.rstrip('\n') for line in open(file)]
    i = 0
    result = {}
    while i < len(lines):
        if lines[i].startswith('>'):
            name = lines[i][1:].split()[0]
            result[name] = ''
            i += 1
            while i < len(lines) and not lines[i].startswith('>'):
                result[name] += lines[i]
                i += 1
    return pd.DataFrame.from_dict(result, orient='index', columns=['sequence'])


def write_fasta(data, output, protein_id_col):
    with open(output, "w") as f:
        for pid, seq in zip(data[protein_id_col].values, data['sequence'].values):
            f.write(f">{pid}")
            f.write("\n")
            f.write(seq)
            f.write("\n")


def get_number_of_valid_fastas(input_fasta, threads):
    """
    To check if number of sequences in FASTA is less than number of threads -> otherwise will try to run rpsblast et al with empty queries
    Returns the number of valid FASTA files
    """
    return min(int(check_output(f"grep -c '>' {input_fasta}", shell=True).decode().rstrip('\n')), threads)


def replace_spaces_with_underscores(file, tmp_dir):
    timed_message('Replacing spaces with underscores')
    run_pipe_command(f"sed -e 's/ /_/g' {file} > {tmp_dir}/tmp.fasta")
    return f'{tmp_dir}/tmp.fasta'


def split_fasta_by_threads(file, output_basename, threads):
    timed_message(f'Splitting {file}')
    fasta = parse_fasta_on_memory(file)
    keys = list(split(fasta.index, threads))
    for i in range(threads):
        with open(f'{output_basename}_{i}.fasta', 'w') as f:
            for key in keys[i]:
                f.write(f'>{key}\n{fasta.loc[key, "sequence"]}\n')
    timed_message(f'Finished splitting {file}')


def set_debug(enabled):
    """Set shared command logging after modules have been imported."""
    global print_commands
    print_commands = bool(enabled)
