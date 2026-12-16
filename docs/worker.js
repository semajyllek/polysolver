// Runs the polysolver CLI (compiled to WebAssembly by tools/build_web.sh) off the page's thread.
// The wasm is compiled once; each command gets a fresh instance, so no state leaks between runs.
importScripts("polysolver.js");

const compiled = WebAssembly.compileStreaming
    ? WebAssembly.compileStreaming(fetch("polysolver.wasm"))
    : fetch("polysolver.wasm").then(r => r.arrayBuffer()).then(b => WebAssembly.compile(b));

compiled.then(() => postMessage({ type: "ready" }),
              e => postMessage({ type: "fatal", text: "Could not load the engine: " + e }));

onmessage = async ({ data: { id, args } }) => {
    const send = (stream, text) => postMessage({ type: "line", id, stream, text });
    const wasmModule = await compiled;
    let code = null;
    const start = performance.now();
    try {
        const instance = await createPolysolver({
            // reuse the compiled module instead of fetching and compiling per run
            instantiateWasm(imports, done) {
                WebAssembly.instantiate(wasmModule, imports).then(inst => done(inst, wasmModule));
                return {};
            },
            print: text => send("out", text),
            printErr: text => send("err", text),
            onExit: status => { code = status; },
        });
        const ret = instance.callMain(args);
        if (code === null) code = ret;
    } catch (e) {
        // ExitStatus is a normal exit; anything else (stack overflow, out of memory) is a crash
        if (e && e.name === "ExitStatus") code = e.status;
        else { send("err", "The engine stopped: " + (e && e.message ? e.message : e)); code = -1; }
    }
    postMessage({ type: "done", id, code: code ?? 0, ms: performance.now() - start });
};
