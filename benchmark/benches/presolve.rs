//! Instruction counts of presolve under Callgrind on a fixed subset of
//! the corpus. Loading and dropping the result happen outside the measurement.

use benchmark::{mps, run};
use gungraun::{
    Callgrind, LibraryBenchmarkConfig, library_benchmark, library_benchmark_group, main,
};
use presolve::result::PresolveResult;
use presolve::{Presolver, Problem};
use std::hint::black_box;
use std::path::Path;

fn load(instance: &str) -> (Presolver, Problem) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("data")
        .join(format!("{instance}.mps.gz"));
    let problem = mps::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    (run::presolver(), problem)
}

#[library_benchmark(setup = load)]
#[bench::ken_11("kennington/ken-11")]
#[bench::cre_b("kennington/cre-b")]
#[bench::boyd1("maros-meszaros/BOYD1")]
#[bench::cvxqp1_l("maros-meszaros/CVXQP1_L")]
#[bench::q25fv47("maros-meszaros/Q25FV47")]
#[bench::academictimetablesmall("miplib/academictimetablesmall")]
#[bench::brazil3("miplib/brazil3")]
#[bench::irish_electricity("miplib/irish-electricity")]
#[bench::d2q06c("netlib/D2Q06C")]
#[bench::greenbea("netlib/GREENBEA")]
#[bench::qplib_8785("qplib/QPLIB_8785")]
#[bench::qplib_8790("qplib/QPLIB_8790")]
#[bench::qplib_8845("qplib/QPLIB_8845")]
fn default((presolver, problem): (Presolver, Problem)) -> PresolveResult {
    black_box(presolver.presolve(black_box(problem)))
}

library_benchmark_group!(name = profiles, benchmarks = [default]);

main!(
    config = LibraryBenchmarkConfig::default().tool(Callgrind::with_args(["--cache-sim=no"])),
    library_benchmark_groups = profiles
);
