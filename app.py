import os
from urllib.parse import quote

from flask import Flask, jsonify, render_template, request
from werkzeug.middleware.proxy_fix import ProxyFix

from interpreter import views

app = Flask(
    __name__,
    template_folder=os.path.join(os.path.dirname(__file__), "interpreter", "templates"),
    static_folder=os.path.join(os.path.dirname(__file__), "interpreter", "static"),
)
app.wsgi_app = ProxyFix(app.wsgi_app, x_for=1, x_proto=1, x_host=1, x_prefix=1)

app.add_url_rule("/", view_func=views.index, methods=["GET"])
app.add_url_rule("/results", view_func=views.results, methods=["POST"])
app.add_url_rule("/api/interpret", view_func=views.api_interpret, methods=["GET", "POST"])

app.jinja_env.filters["urlencode"] = lambda value: quote(value or "")


@app.errorhandler(404)
def not_found(_error):
    return render_template("404.html"), 404


@app.errorhandler(500)
def server_error(_error):
    if request.path.startswith("/api/"):
        return jsonify({"status": "error", "success": False, "message": "This variant could not be interpreted."}), 500
    return render_template("500.html", mutation=request.form.get("mutation", "")), 500


application = app

if __name__ == "__main__":
    port = int(os.environ.get("PORT", "8000"))
    app.run(host="0.0.0.0", port=port, debug=True)
