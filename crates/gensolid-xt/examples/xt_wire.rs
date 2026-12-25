//! Pipe one XT file to the native display-only wire reader.
use gensolid_xt::preview::read_wire_preview;
use std::io::{self, Read, Write};

fn run(input: &[u8]) -> Result<(), Box<dyn std::error::Error>> {
    let wire = read_wire_preview(input)?;
    let warning = if wire.missing > 0 {
        format!("仅供预览，{} 条边未能显示", wire.missing)
    } else {
        String::new()
    };
    // schema is drawn exclusively from the provider's literal allowlist.
    let mut stdout = io::BufWriter::new(io::stdout().lock());
    write!(
        stdout,
        r#"{{"kind":"xt-wire","schema":"{}","bodies":{},"warning":"{}","positions":["#,
        wire.schema, wire.bodies, warning
    )?;
    for (i, v) in wire.positions.iter().enumerate() {
        if i != 0 {
            stdout.write_all(b",")?
        }
        write!(stdout, "{v}")?
    }
    stdout.write_all(br#"],"triangles":[],"lines":["#)?;
    for (i, id) in wire.lines.iter().enumerate() {
        if i != 0 {
            stdout.write_all(b",")?
        }
        write!(stdout, "{id}")?
    }
    stdout.write_all(b"]}")?;
    stdout.flush()?;
    Ok(())
}

fn main() -> std::process::ExitCode {
    let mut input = Vec::new();
    let limit = parasolid_core::DocumentLimits::default().max_file_size as u64;
    if let Err(err) = io::stdin()
        .take(limit + 1)
        .read_to_end(&mut input)
        .map_err(Into::into)
        .and_then(|_| run(&input))
    {
        eprintln!("{err}");
        return std::process::ExitCode::FAILURE;
    }
    std::process::ExitCode::SUCCESS
}
