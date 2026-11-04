// Derive the base path dynamically so this works whether served at /
// or under a sub-path like /dmd-interpreter/ via an nginx proxy.
const _base = window.location.pathname.replace(/\/[^/]*$/, '');
const API_URL = _base + '/api/interpret';

document.addEventListener('DOMContentLoaded', () => {
    initExonSvg();

    // Attach form submit
    const form = document.getElementById('search-form');
    form.addEventListener('submit', async (e) => {
        e.preventDefault();
        const mutInput = document.getElementById('mutation-input').value.trim();
        if (!mutInput) return;

        await interpretMutation(mutInput);
    });
});

function escapeHtml(value) {
    const element = document.createElement('div');
    element.textContent = value === undefined || value === null ? '' : String(value);
    return element.innerHTML.replace(/"/g, '&quot;');
}

function initExonSvg() {
    const container = document.getElementById('exon-svg-container');
    const width = 800;
    const height = 150;
    const ns = 'http://www.w3.org/2000/svg';
    const svg = document.createElementNS(ns, 'svg');
    svg.setAttribute('viewBox', `0 0 ${width} ${height}`);
    svg.setAttribute('width', '100%');
    svg.setAttribute('height', '100%');

    const cols = 20;
    const rectW = 35;
    const rectH = 25;
    const pad = 5;

    // Range-selection state
    let anchorExon = null;

    for (let i = 1; i <= 79; i++) {
        let row = Math.floor((i - 1) / cols);
        let col = (i - 1) % cols;

        // Group for tooltip
        const g = document.createElementNS(ns, 'g');
        g.classList.add('exon-group');
        g.setAttribute('transform', `translate(${col * (rectW + pad) + 10}, ${row * (rectH + pad) + 10})`);

        const rect = document.createElementNS(ns, 'rect');
        rect.setAttribute('width', rectW);
        rect.setAttribute('height', rectH);
        rect.setAttribute('rx', 4);
        rect.setAttribute('ry', 4);
        rect.classList.add('exon-rect');
        rect.dataset.exon = i;

        const text = document.createElementNS(ns, 'text');
        text.setAttribute('x', rectW / 2);
        text.setAttribute('y', rectH / 2 + 4);
        text.setAttribute('text-anchor', 'middle');
        text.setAttribute('fill', 'white');
        text.setAttribute('font-size', '10px');
        text.setAttribute('font-family', 'Arial');
        text.setAttribute('pointer-events', 'none');
        text.textContent = i;

        g.appendChild(rect);
        g.appendChild(text);

        g.addEventListener('click', () => {
            const input = document.getElementById('mutation-input');

            if (anchorExon === null) {
                // First click: mark as anchor (pending second click for range)
                anchorExon = i;
                document.querySelectorAll('.exon-rect').forEach(r => {
                    r.classList.remove('selected');
                    r.classList.remove('anchor');
                });
                rect.classList.add('anchor');
                input.value = `Deletion of exon ${i}`;
            } else if (anchorExon === i) {
                // Click same exon again: deselect
                anchorExon = null;
                rect.classList.remove('anchor');
                rect.classList.remove('selected');
                input.value = '';
            } else {
                // Second click: resolve the full range
                const lo = Math.min(anchorExon, i);
                const hi = Math.max(anchorExon, i);
                document.querySelectorAll('.exon-rect').forEach(r => {
                    const n = parseInt(r.dataset.exon);
                    r.classList.remove('anchor');
                    r.classList.toggle('selected', n >= lo && n <= hi);
                });
                input.value = lo === hi
                    ? `Deletion of exon ${lo}`
                    : `Deletion of exons ${lo}-${hi}`;
                anchorExon = null;
            }
        });

        svg.appendChild(g);
    }

    container.innerHTML = '';
    container.appendChild(svg);
}


async function interpretMutation(mut) {
    const loader = document.getElementById('loader-container');
    const results = document.getElementById('results-container');
    const triage = document.getElementById('triage-container');
    const errorBlock = document.getElementById('error-container');

    loader.style.display = 'block';
    results.style.display = 'none';
    triage.style.display = 'none';
    errorBlock.style.display = 'none';

    try {
        const res = await fetch(API_URL, {
            method: 'POST',
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ mutation: mut })
        });

        const data = await res.json();
        loader.style.display = 'none';

        if (!res.ok) {
            if (data.status === 'error') {
                errorBlock.style.display = 'block';
                errorBlock.innerHTML = `<h3><center><c style="color:red">${data.message}</c></center></h3>`;
            } else {
                throw new Error("Bad response");
            }
            return;
        }

        if (data.status === "triage") {
            renderTriage(data.triage);
            return;
        }

        const resultData = data.result || data;
        renderResults(resultData);

    } catch (e) {
        loader.style.display = 'none';
        errorBlock.style.display = 'block';
        errorBlock.innerHTML = `<h3><center><c style="color:red">Server Error. Please try again later.</c></center></h3>`;
        console.error(e);
    }
}

function renderTriage(data) {
    const container = document.getElementById('triage-container');
    container.style.display = 'block';
    container.innerHTML = `
        <div class="well">
            <h4 style="color: #ED037C">${data.title}</h4>
            <p>${data.body}</p>
            ${renderTriageInputs(data)}
        </div>
    `;
}

function renderTriageInputs(data) {
    let html = '';
    if (data.input) {
        html += `
          <form id="triage-form" style="margin-top: 15px;">
              <input type="text" id="triage-input" class="form-control" value="${escapeHtml(data.input.value)}" placeholder="${escapeHtml(data.input.placeholder)}" style="height: 50px; font-size: 18px; margin-bottom: 10px;">
              <small class="text-muted"><p>${data.input.help || ''}</p></small>
              <button class="btn btn-action" type="submit">Interpret</button>
          </form>
       `;
    }
    if (data.options) {
        html += `<div style="display:flex; flex-direction:column; gap:8px; margin-top: 15px;">`;
        data.options.forEach(opt => {
            html += `<button type="button" class="btn btn-primary triage-option" data-value="${escapeHtml(opt.value)}" style="white-space: normal;">${escapeHtml(opt.label)}</button>`;
        });
        html += `</div>`;
    }

    setTimeout(() => {
        document.querySelectorAll('.triage-option').forEach(button => {
            button.addEventListener('click', () => interpretMutation(button.dataset.value));
        });
        const frm = document.getElementById('triage-form');
        if (frm) {
            frm.addEventListener('submit', (e) => {
                e.preventDefault();
                const val = document.getElementById('triage-input').value;
                interpretMutation(val);
            });
        }
    }, 100);

    return html;
}

function renderResults(data) {
    const container = document.getElementById('results-container');
    container.style.display = 'block';

    // Scroll the results into view smoothly
    setTimeout(() => {
        container.scrollIntoView({ behavior: 'smooth', block: 'start' });
    }, 50);

    // Header
    const title = document.getElementById('res-title');
    title.innerText = `Interpreting: ${data.user_inp}`;

    // Overview Tab
    const hgvs = escapeHtml(`${data.transcript}:${data.hgvs}`);
    const mutalyzerUrl = `https://mutalyzer.nl/normalizer/${encodeURIComponent(data.transcript)}:${encodeURIComponent(data.hgvs)}`;
    document.getElementById('res-hgvs').innerHTML = `${hgvs} <a href="${escapeHtml(mutalyzerUrl)}" target="_blank" class="modern-tooltip" style="margin-left:5px;"><i class="glyphicon glyphicon-link"></i><span class="tooltiptext">Verify variant at Mutalyzer</span></a>`;
    document.getElementById('res-geno38').textContent = data.ghgvs || 'N/A';
    document.getElementById('res-geno19').textContent = data.ghgvs19 || 'N/A';
    document.getElementById('res-muttype').textContent = data.mutype || 'N/A';
    document.getElementById('res-exons').textContent = formatExons(data.exons);
    document.getElementById('res-domains').innerHTML = data.domains || 'N/A';
    document.getElementById('res-length').textContent = formatLength(data.length_mutation);
    document.getElementById('res-consq').innerHTML = (data.consequence || '') + (data.consequence_message || '');
    document.getElementById('res-frame-notes').innerHTML = (data.frame_notes || [])
        .map(note => `<small><i>${escapeHtml(note)}</i></small>`)
        .join('<br>');
    document.getElementById('res-therapy').innerHTML = data.therapy || '';
    document.getElementById('res-insilico-summary').innerHTML = [data.splice_message, data.motif_message, data.insilico_message]
        .filter(Boolean)
        .join('<br>');
    document.getElementById('res-clinvar').innerHTML = data.cv || '';

    renderInSilico(data);
    renderTherapies(data);

    // Render myVariant
    if (data.mv_results && data.mv_results.length !== 0 && data.mv_results !== "No records found.") {
        try {
            const json = typeof data.mv_results === 'string' ? JSON.parse(data.mv_results) : data.mv_results;
            document.getElementById('res-myvariant').innerHTML = buildDrilldown(json);
            attachDrilldownHandlers();
        } catch (e) {
            document.getElementById('res-myvariant').innerHTML = `<pre>${typeof data.mv_results === 'string' ? data.mv_results : JSON.stringify(data.mv_results, null, 2)}</pre>`;
        }
    } else {
        document.getElementById('res-myvariant').innerHTML = `<i>No records found.</i>`;
    }
}

function formatExons(exons) {
    if (!Array.isArray(exons)) return exons || '';
    return exons.length > 1 ? `${exons[0]}-${exons[exons.length - 1]}` : String(exons[0] ?? '');
}

// A delins length is [deleted, inserted, summary]; every other length is a number.
function formatLength(length) {
    if (Array.isArray(length)) return `${length[0]} deleted, ${length[1]} inserted`;
    return length || '0';
}

function renderInSilico(data) {
    document.getElementById('res-insilico-none').style.display = data.large_deletion ? 'block' : 'none';
    document.getElementById('res-insilico-detail').style.display = data.large_deletion ? 'none' : 'block';

    document.getElementById('res-nsfp-score').innerHTML = data.nsfp_score || 'N/A';
    ['sift', 'polyphen', 'lrt', 'mutationtaster', 'mutationassessor', 'fathmm', 'provean', 'metasvm'].forEach(tool => {
        document.getElementById(`res-${tool}`).innerHTML = data[tool] || '';
    });

    document.getElementById('res-rescueese').innerHTML = data.rescueese || '';
    document.getElementById('res-esefinder-row').innerHTML = `<td>ESEFinder</td>${data.esefinder || '<td></td><td></td>'}`;
    document.getElementById('res-ess').innerHTML = data.ess_message || '';

    const spliceRows = (data.splice_result || []).map(row => `<tr>${row}</tr>`);
    if (data.splice_message2) {
        spliceRows.unshift(`<tr><th colspan="4">${data.splice_message2}</th></tr>`);
    }
    document.getElementById('res-splice-rows').innerHTML = spliceRows.join('');
}

function renderTherapies(data) {
    document.getElementById('res-skips').innerHTML = (data.posskip || [])
        .filter(Boolean)
        .map(skip => `<tr><td>${skip}</td></tr>`)
        .join('');
    document.getElementById('res-readthrough').innerHTML = data.readthrough_elig || '';
}

function buildDrilldown(obj) {
    if (typeof obj !== 'object' || obj === null) {
        return `<span>${obj}</span>`;
    }

    if (Array.isArray(obj)) {
        if (obj.length === 0) return '<span>[]</span>';
        let html = '<ul>';
        obj.forEach(item => {
            html += `<li>${buildDrilldown(item)}</li>`;
        });
        html += '</ul>';
        return html;
    }

    let html = '';
    for (let key in obj) {
        if (Object.prototype.hasOwnProperty.call(obj, key)) {
            const val = obj[key];
            if (typeof val === 'object' && val !== null) {
                html += `<button class="drilldown-btn">${key} &#9660;</button>`;
                html += `<div class="drilldown-content">${buildDrilldown(val)}</div>`;
            } else {
                html += `<div style="padding: 4px; border-bottom: 1px solid #f0f4f8;"><b>${key}:</b> <span class="badge-modern">${val}</span></div>`;
            }
        }
    }
    return html;
}

function attachDrilldownHandlers() {
    const acc = document.getElementsByClassName("drilldown-btn");
    for (let i = 0; i < acc.length; i++) {
        // Clone and replace to remove old listeners
        const newBtn = acc[i].cloneNode(true);
        acc[i].parentNode.replaceChild(newBtn, acc[i]);

        newBtn.addEventListener("click", function () {
            this.classList.toggle("active");
            const panel = this.nextElementSibling;
            if (panel.style.display === "block") {
                panel.style.display = "none";
                this.innerHTML = this.innerHTML.replace("&#9650;", "&#9660;");
            } else {
                panel.style.display = "block";
                this.innerHTML = this.innerHTML.replace("&#9660;", "&#9650;");
            }
        });
    }
}
