//! Usage: `probe <out.tsv> [max twist degree, default 4]`.
use probe::sweep::run;
use std::env::args;
use std::error::Error;
use std::path::Path;

fn main() -> Result<(), Box<dyn Error>> {
    let mut a = args().skip(1);
    let out = a
        .next()
        .ok_or("usage: probe <out.tsv> [max twist degree, default 4]")?;
    let deg = a.next().map_or(Ok(4), |d| d.parse())?;
    print!("{}", run(Path::new(&out), deg)?);
    Ok(())
}
