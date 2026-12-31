# Antibody Triage for desktop assistants

Get the files under **Assets** on the [v0.14.1 release page](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/tag/v0.14.1). The GitHub source archives are for developers. Download `example.csv` and just one of the three packages. Try the synthetic panel before using your own data.

## ChatGPT

1. Open **Plugins** on the web and use **Add ZIP file** to import `antibody-triage.zip` if your account offers it. Enable the plugin in a chat with file and Python execution access. If using the desktop app, check that the same workspace shows the imported plugin.
2. Attach `example.csv`. Ask “Use Antibody Triage to review this file and show me the shortlist, the alternatives and the downloadable reports.”
3. Expect Lead-B and Lead-C, with Lead-D as an alternative. If the app cannot execute the bundled script, use the CLI instructions below. An explanation without generated files does not verify a run.

The ZIP contains a skill and its Python source. A client that only accepts a remote MCP URL cannot use a local path as a URL. No remote service is required or hosted by this project.

## Claude Desktop

1. Make a dedicated folder for approved CSVs. Put `example.csv` there. Install Python 3.11+ if needed. The extension calls `python` on Windows or `python3` on macOS.
2. In Settings, open Extensions and use the advanced installation option to select `antibody-triage.mcpb`. Review the local extension and choose that folder as the CSV inbox. This is a custom unsigned extension. Follow your organization's software policy.
3. Enable the extension. Ask “Run triage_antibodies on example.csv in my inbox. Use two slots and show me where to open the report.” Approve the tool call if prompted. Local paths refer to the machine running the extension.
4. To test without a file, ask “Run the synthetic Antibody Triage demo.” To analyze additional files, ask for one call per filename. Keep unrelated files outside the inbox.

## Codex, Claude Code and other local clients

The ZIP contains Codex and Claude Code manifests plus the same skill. If your client accepts a plugin directory, extract the ZIP into a dedicated folder, preserving the hidden manifest directories. For Claude Code, run `claude --plugin-dir ./antibody-triage` from the parent of that extracted folder. Ask the assistant to run Antibody Triage on an accessible CSV. For Codex with local MCP support, the following alternative only needs `triage.pyz`.

In a **stdio** server configuration, set the command to the absolute Python executable and pass each of the following arguments separately. Replace paths with absolute paths on your machine.

~~~json
["-I", "-S", "/path/to/triage.pyz", "--mcp", "--inbox", "/path/to/inbox"]
~~~

The local server exposes one tool, `triage_antibodies`. Supply exactly one of `{"filename":"example.csv"}`, `{"demo":true}` or `{"csv_text":"..."}`. You can include a positive integer `budget` in the same object. File input is limited to regular CSVs directly in the inbox. MCP inputs are limited to 1 MiB each. The server uses standard input and output and opens no listening port.

## Standalone CLI

Open a terminal in the download folder. Use `python3` if that is the name of your Python 3.11+ executable. No pip install is needed.

~~~bash
python triage.pyz --demo
python triage.pyz example.csv
python triage.pyz --budget 3 --reports results "panel one.csv" "panel two.csv"
~~~

Each CSV has its own budget and output directory. By default, open **AntibodyTriage → Reports** in your home folder. The CLI prints one JSON summary per successful panel. A bad panel produces a JSON error on standard error and a nonzero exit status. Other valid panels still run. The MCP server returns paths to local files. A hosted skill may instead export files from its execution environment.

## Prepare a panel

~~~csv
candidate_id,sec_monomer_pct,tagg_C,tm1_C
A,99.1,68,65|66|67
B,97.1|97.3|97.5,65,62
C,96.8|97.1|97.4,65,63
~~~

Use one row per candidate, decimal points, and a vertical bar between repeated measurements. Keep the assay, units, format and formulation comparable. Leave unavailable measurements empty. If a required header is missing, check the measurement name and unit with the data provider. Do not substitute binding affinity or a different thermal measurement. Split mixed panels before running. The screening rule never fills a slot by relaxing a gate. See the [method and evidence](../README.md) for interpretation.

## Privacy and verification

The Python runner works offline. A chat host may process attachments, prompts, identifiers, results or reports remotely and retain them. Use the standalone command for confidential files unless your organization approves the host. Reports include candidate identifiers. Keep output directories private.

Check the downloaded file against `SHA256SUMS.txt` with `Get-FileHash .\triage.pyz` in PowerShell or `shasum -a 256 triage.pyz` on macOS. For a source rebuild, use Python 3.13 at the tagged repository root and a new destination.

~~~bash
python -m triage.package local/build
python -m unittest tests.test_desktop
~~~

The tests compare the packaged outputs with the source, verify reproducible archives, exercise Unicode paths, invalid inputs, mixed-success batches and the MCP handshake and tool calls. They do not automate installation, entitlement checks or chat behavior inside proprietary clients.

[OpenAI plugin help](https://help.openai.com/) · [MCP bundle manifest](https://github.com/modelcontextprotocol/mcpb/blob/main/MANIFEST.md) · [Claude Code plugins](https://code.claude.com/docs/en/plugins)
