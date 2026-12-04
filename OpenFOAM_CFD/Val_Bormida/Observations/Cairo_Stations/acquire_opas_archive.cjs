// Submit and collect public Dataview downloads using the site's anonymous station workflow.
// Usage: node acquire_opas_archive.cjs YYYY-MM-DD YYYY-MM-DD DIRECTORY
const fs = require("node:fs/promises");
const path = require("node:path");
const {createHash} = require("node:crypto");
const {webkit} = require("playwright-core");

const source = "https://opas.isprambiente.it/str_dataview_download";
const sites = {1043: "Mazzucca", 1044: "Bragno", 1187: "Sanguinetti", 1045: "Nazionale", 1047: "Rio Parasacco"};
const [from, to, destination] = process.argv.slice(2);
const iso = /^\d{4}-\d{2}-\d{2}$/;
if (!iso.test(from) || !iso.test(to) || from > to || !destination) {
    throw new Error("Specify a start date, an end date and a capture directory");
}
const uiDate = value => value.split("-").reverse().join("/");
const period = uiDate(from) + " - " + uiDate(to);
const replyTo = (page, route) => page.waitForResponse(r => new URL(r.url()).pathname === route);

async function submit(page, code) {
    await page.goto(source, {waitUntil: "domcontentloaded"});
    await page.locator('.btn-down[data-type="station"]').click();
    await page.locator("#dw-date").click();
    await page.evaluate(([start, end]) => {
        const picker = window.jQuery("#dw-date").data("daterangepicker");
        picker.setStartDate(start);
        picker.setEndDate(end);
    }, [uiDate(from), uiDate(to)]);
    await page.locator(".applyBtn:visible").click();
    if (await page.locator("#dw-date").inputValue() !== period) throw new Error("Wrong date range");
    await page.locator("#dw-temp").selectOption({label: "Orario (GMT)"});
    const option = page.locator('#duallistbox_stat option[value="' + code + '"]');
    await option.waitFor({state: "attached"});
    const station = page.locator("#ms-duallistbox_stat .ms-selectable").getByText(await option.innerText(), {exact: true});
    const stationParameters = page.waitForResponse(r => {
        const form = new URLSearchParams(r.request().postData() || "");
        return new URL(r.url()).pathname === "/str_dataview_get_params" &&
            form.get("stations") === JSON.stringify([code]);
    });
    const [reply] = await Promise.all([stationParameters, station.click()]);
    const expected = (await reply.json()).params.map(param => String(param.parameter_id)).sort();
    await page.waitForFunction(ids => Array.from(document.querySelectorAll("#duallistbox_param option"),
        o => o.value).sort().join(",") === ids.join(","), expected);
    await page.locator(".col-param .select-all:visible").click();
    const selected = await page.locator("#duallistbox_stat option:checked").evaluateAll(opts => opts.map(o => o.value));
    const parameters = await page.locator("#duallistbox_param option:checked").allTextContents();
    if (selected.length !== 1 || selected[0] !== code || !parameters.length || parameters.length !== expected.length) {
        throw new Error("Wrong station/parameters");
    }
    const [ack] = await Promise.all([replyTo(page, "/str_dataview_get_data"), page.locator("#dw-submit").click()]);
    if (!ack.ok() || (await ack.text()).trim() !== "1") throw new Error("Download request did not succeed");
    return parameters;
}

async function run() {
    await fs.mkdir(destination, {recursive: true});
    const browser = await webkit.launch();
    const stateFile = path.join(destination, ".download-session.json");
    const state = await fs.readFile(stateFile, "utf8").catch(e => {
        if (e.code !== "ENOENT") throw e;
    });
    const context = await browser.newContext(state ? {storageState: JSON.parse(state)} : {});
    try {
        const page = await context.newPage();
        const pending = new Map();
        for (const [code, label] of Object.entries(sites)) {
            const basename = path.join(destination, code);
            const previous = await fs.readFile(basename + ".json", "utf8").catch(e => {
                if (e.code !== "ENOENT") throw e;
            });
            if (previous) {
                const receipt = JSON.parse(previous);
                const zip = await fs.readFile(basename + ".zip");
                if (receipt.sha256 !== createHash("sha256").update(zip).digest("hex") ||
                        receipt.from !== from || receipt.to !== to || receipt.code !== code) {
                    throw new Error("Inconsistent existing capture for " + code);
                }
                continue;
            }
            const parameters = await submit(page, code);
            pending.set(code, {code, label, from, to, parameters, source, step: "Orario (GMT)"});
        }
        if (pending.size) await page.goto(source, {waitUntil: "domcontentloaded"});
        const deadline = Date.now() + 10 * 60 * 1000;
        while (pending.size && Date.now() < deadline) {
            for (const [code, receipt] of pending) {
                const row = page.locator(".downloads-container li").filter({hasText: receipt.label}).filter({hasText: period});
                const link = row.getByText("Scarica zip", {exact: false});
                if (!await link.count()) continue;
                const url = new URL(await link.getAttribute("href"), source);
                if (url.origin !== new URL(source).origin) throw new Error("Unexpected download origin");
                const response = await page.request.get(url.href);
                const zip = await response.body();
                if (!response.ok() || zip.subarray(0, 4).toString("hex") !== "504b0304") {
                    throw new Error("Invalid download for " + code);
                }
                receipt.sha256 = createHash("sha256").update(zip).digest("hex");
                receipt.bytes = zip.length;
                const basename = path.join(destination, code);
                await fs.writeFile(basename + ".zip.tmp", zip);
                await fs.rename(basename + ".zip.tmp", basename + ".zip");
                await fs.writeFile(basename + ".json", JSON.stringify(receipt, null, 2) + "\n");
                pending.delete(code);
                console.log(code, receipt.parameters.join(", "), receipt.bytes);
            }
            if (pending.size) await page.waitForTimeout(5000);
        }
        if (pending.size) throw new Error("Packages still pending: " + [...pending.keys()].join(", "));
        await fs.rm(stateFile, {force: true});
    } catch (error) {
        await fs.writeFile(stateFile, JSON.stringify(await context.storageState()), {mode: 0o600});
        throw error;
    } finally {
        await browser.close();
    }
}
run().catch(error => { console.error(error.message); process.exitCode = 1; });
