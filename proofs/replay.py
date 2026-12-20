"""Reproduce the computational claims. Does not use the saved logs as inputs."""
from pathlib import Path
import os
import sys
import subprocess
import tempfile
import argparse
import hashlib

ROOT=Path(__file__).resolve().parent


def python_file(relative,*args,data=None):
    file=ROOT/relative
    subprocess.run([sys.executable,"-B",str(file),*args],cwd=file.parent,
                   input=data,check=True)


def compile_test(source,*extra,with_openmp=False):
    flags=["-std=c++17","-O3","-Wall","-Wextra","-Werror","-ftrapv",
           "-D_GLIBCXX_ASSERTIONS"]
    with tempfile.TemporaryDirectory(prefix="comparison-") as temp:
        exe=Path(temp)/("check.exe" if os.name=="nt" else "check")
        cmd=[os.environ.get("CXX","g++"),*flags,*extra,
             str(ROOT/"obstruction"/source),"-o",str(exe)]
        if with_openmp:
            cmd.append("-fopenmp")
        subprocess.run(cmd,cwd=temp,check=True)
        txt=subprocess.check_output([str(exe)],cwd=temp)
        print("\n".join(txt.decode("ascii").splitlines()),flush=True)
        return txt


def archive_hashes():
    manifest=ROOT/"SHA256SUMS"
    if not manifest.is_file():
        raise FileNotFoundError(manifest)
    for line in manifest.read_text(encoding="utf8").splitlines():
        expected,filename=line.split("  ",1)
        target=ROOT/filename
        if hashlib.sha256(target.read_bytes()).hexdigest()!=expected:
            raise ValueError("file hash mismatch: "+filename)
    print("Archive digests verified",flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("task",nargs="?",default="main",choices=[
        "hashes","main","alternate","cross","study","size","density","pressure","stages","pointwise","joint","orders","scalar",
        "local","tests","diagnostic","full"])
    parser.add_argument("--serial",action="store_true",
                        help="omit OpenMP when compiling the obstruction program")
    a=parser.parse_args()
    def want(mode):
        return a.task==mode or a.task=="full"
    if want("hashes"):
        archive_hashes()
    if want("tests"):
        python_file("tests.py")
        python_file("check_structure.py")
        python_file("flow.py")
        python_file("check_flow.py")
        python_file("check_layers.py")
    if want("local"):
        python_file("local/branches.py")
        python_file("local/tail.py")
        python_file("local/adaptive.py")
        python_file("local/selector.py")
        python_file("local/counterexample.py")
        python_file("local/path_test.py")
    if want("main"):
        python_file("upper/verify.py")
    if want("alternate"):
        python_file("upper/verify.py","--alternate")
    if want("cross"):
        python_file("upper/cross.py")
    if want("study"):
        python_file("upper/verify.py","--study")
    if want("density"):
        python_file("upper/cofactor.py")
    elif want("size"):
        python_file("upper/size.py")
    if want("pressure"):
        python_file("obstruction/order_flow.py")
    if want("stages"):
        python_file("obstruction/stages.py")
    if want("pointwise"):
        python_file("obstruction/pointwise.py")
    if want("scalar"):
        compile_test("barrier.cpp")
    if want("joint"):
        compile_test("joint.cpp",with_openmp=not a.serial)
    if want("orders"):
        data=compile_test("joint.cpp","-DANY_ORDER",with_openmp=not a.serial)
        python_file("obstruction/pair_ceiling.py",data=data)
    if want("diagnostic"):
        compile_test("second.cpp")


if __name__=="__main__":
    main()


